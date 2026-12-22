#!/usr/bin/env python3
"""Deterministic synthetic SMR + HEIDI fixture generator (Python stdlib only).

Usage:
    python3 tests/generate_synthetic.py --output-dir <dir> [--seed <int>]
        [--individuals <int>] [--snps <int>] [--probes <int>]

Fixed outputs under --output-dir:
    reference.bed / reference.bim / reference.fam
        PLINK SNP-major binary genotypes (magic 0x6C 0x1B 0x01), BIM, FAM.
    gwas.ma
        8-column SMR GWAS summary: SNP A1 A2 freq b se p N.
    eqtl.qfile
        Official 14-column query file:
        SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation b SE p
    my.flist
        SMR ESD list with header:
        Chr Probe gd Probe_bp Gene Orientation PathOfEsd
    esd/<probe_id>.esd
        Per-probe 9-column ESD files: Chr SNP Bp A1 A2 Freq Beta se p.
    manifest.json
        Seed, dimensions, truth (per-probe theta / heterogeneity / top_snp),
        SNP and probe metadata, file SHA-256 hashes, and optionally SNP-major
        dosages (null = missing) when total dosage cells <= 2,000,000 (or forced
        via --include-dosages; suppressed via --no-include-dosages).

Determinism and path conventions:
    * Only random.Random(seed) and deterministic IEEE-754 double arithmetic are
      used. No wall-clock time, absolute paths, or unordered set iteration affect
      file bytes. Same parameters produce byte-identical files in any directory.
    * my.flist PathOfEsd values are absolute paths to esd/<probe_id>.esd (SMR
      opens PathOfEsd relative to the process working directory, not the flist
      directory). Consequently my.flist (and its manifest hash) depends on the
      output-dir path; two runs to the same --output-dir are byte-identical, and
      two runs with different --output-dir values produce byte-identical files
      for all non-path-containing outputs.
    * A1 is the effect allele everywhere (BIM column 5, .ma A1, qfile/ESD A1).
      Dosages count A1 copies in {0, 1, 2}. Freq in every summary file is computed
      from the same dosage matrix as sum(A1 dosage) / (2 * non-missing count)
      over non-missing genotypes (identical to SMR's calcu_mu / 2).

Statistical design:
    * Dosages are simulated with a Gaussian-copula LD-block model (controlled LD
      blocks, varying MAF, small genotype missingness). LD r(s, t) used to build
      summary statistics is Pearson correlation of mean-imputed centered A1
      dosages, matching SMR's reference-panel LD convention.
    * One shared GWAS summary vector (.ma) has marginal z_g(s) = Z_GWAS * r(s, c)
      centered on shared cis signal SNP c. Homogeneous probes have eQTL z_e(s)
      proportional to r(s, c) within the local LD block of c, giving
      b_g = theta_k * b_e on the SNPs tested by SMR/HEIDI (top SNP and all
      HEIDI-filtered SNPs), strong cis top eQTL at c, and enough HEIDI SNPs inside
      a compact LD block (fully inside a 100 kb --make-bld window). Probe 1 (when
      --probes >= 2) is a heterogeneity probe with a distinct expected top SNP
      and deterministic perturbation on non-top eQTL z-scores that pushes per-SNP
      GWAS/eQTL ratios away from the top SNP ratio while staying inside HEIDI's
      eQTL and LD filters.
    * A few background SNPs on chr 4 carry null eQTL effects (|z| <= 2) on all
      probes: dense BESD keeps them while sparse BESD (from either eqtl.qfile or
      my.flist + ESDs) excludes them, so sparse and dense conversions differ in
      cell count and identical sparse cell sets come from qfile and ESD inputs.
    * Every probe's beta/se/p satisfy b = z * se and p = erfc(|b/se| / sqrt(2)).
    * Expected top SNP rule (also recorded in manifest.json):
      among candidate SNPs (cis SNPs on Probe_Chr with |BP - Probe_bp| <=
      cis_window_bp for cis probes; all SNPs in the probe's ESD for trans probes),
      minimize (-abs(b_e / se_e), BP, SNP, bim_index). That is: maximum |z_e|,
      ties broken by smaller BP, then lexicographically smaller SNP ID, then
      smaller 0-based BIM index. Default probes have a strict top-SNP margin so
      SMR's default max_abs_id(b_e/se_e) selection agrees exactly.

Optional trans mode (--include-trans, off by default):
    Keeps the default small cis fixture as the priority; when enabled (requires
    --snps >= 24 and --probes >= 2), the last --probes slot becomes a trans probe
    on chr 3 with a strong trans eQTL LD block on chr 2 (SNP_Chr != Probe_Chr),
    and remaining probes stay cis on chr 1. For --trans analysis in SMR.

The script self-validates genotypes, summary consistency, expected top SNPs
(including float32 eQTL storage rounding as in SMR BESD), and HEIDI candidate
structure before writing, and never invokes smr itself.
"""

import argparse
import hashlib
import json
import math
import os
import random
import struct
import sys
from dataclasses import dataclass
from statistics import NormalDist
from typing import Dict, List, Optional, Sequence, Tuple

# Fixed filenames (shared with regression tests).
BED_NAME = "reference.bed"
BIM_NAME = "reference.bim"
FAM_NAME = "reference.fam"
BFILE_PREFIX = "reference"
GWAS_MA_NAME = "gwas.ma"
QFILE_NAME = "eqtl.qfile"
FLIST_NAME = "my.flist"
ESD_DIR = "esd"
MANIFEST_NAME = "manifest.json"

# SMR / statistical constants (defaults match src/SMR.cpp and src/SMR_data.cpp).
CIS_WINDOW_BP = 2_000_000  # default --cis-itvl = 2000 Kb
P_SMR_CUTOFF = 5.0e-8  # default --p-smr (SMR top eQTL p-value threshold)
P_HETERO_EQTL = 1.5654e-3  # default eQTL p threshold entering HEIDI
LD_R2_LOWER = 0.05  # default --ld-lower-limit (r^2 lower bound)
LD_R2_UPPER = 0.9  # default --ld-upper-limit (r^2 upper bound)
M_HETERO_MIN = 3  # default minimum SNP count for HEIDI
OPT_HETERO_MAX = 20  # default --opt-hetero max SNPs in HEIDI
MAX_NUM_LD = 500  # default MAX_NUM_LD cap before LD filtering
CHI2_1_DF_SCALE = math.sqrt(2.0)

# Simulation constants.
DEFAULT_SEED = 42
DEFAULT_INDIVIDUALS = 64
DEFAULT_SNPS = 48
DEFAULT_PROBES = 4
CIS_START_BP = 1_000_000
SNP_SPACING_BP = 8_000  # 8 kb spacing -> blocks of <=12 SNPs span <= 88 kb (<100 kb LD window)
TARGET_BLOCK_SIZE = 12
MISSING_RATE = 0.015
GWAS_SE_RATIO = 0.5  # se_g = GWAS_SE_RATIO * se_e (larger GWAS than eQTL sample)
Z_GWAS = 16.0  # GWAS marginal z at shared causal cis SNP c
Z_GWAS_TRANS = 14.0  # GWAS marginal z at trans causal SNP when --include-trans
BASE_A1_FREQS = (0.12, 0.20, 0.30, 0.40, 0.48, 0.15, 0.25, 0.35)
HOM_THETA_FIRST = 0.5
HOM_THETA_CYCLE = (-0.5, 0.625, -0.8, 0.45)
HET_NOMINAL_THETA = 0.5
HET_Z_TOP = 14.0
HET_PERTURB_Z_MIN_ABS = 3.8  # above HEIDI z cutoff (~3.1175) with wide margin
HET_PERTURB_Z_MAX_ABS = 11.0  # below heterogeneity probe top |z| = 14.0
MAX_PERTURBED_SNPS = 6
MIN_TARGET_HEIDI_SNPS = 5
MAX_GENOTYPE_ATTEMPTS = 200
DOSAGE_AUTO_MAX_CELLS = 2_000_000

# Non-palindromic allele pairs (never A/T or C/G).
ALLELE_PAIRS = (
    ("A", "G"),
    ("C", "T"),
    ("G", "A"),
    ("T", "C"),
    ("A", "C"),
    ("C", "A"),
    ("G", "T"),
    ("T", "G"),
)

QFILE_HEADER = "SNP\tChr\tBP\tA1\tA2\tFreq\tProbe\tProbe_Chr\tProbe_bp\tGene\tOrientation\tb\tSE\tp"
GWAS_HEADER = "SNP\tA1\tA2\tfreq\tb\tse\tp\tN"
ESD_HEADER = "Chr\tSNP\tBp\tA1\tA2\tFreq\tBeta\tse\tp"
FLIST_HEADER = "Chr\tProbe\tgd\tProbe_bp\tGene\tOrientation\tPathOfEsd"

TOP_SNP_RULE_TEXT = (
    "Among candidate SNPs (for cis probes: SNP.Chr == Probe_Chr and "
    "|BP - Probe_bp| <= cis_window_bp; for trans probes: all SNPs in the probe's "
    "ESD), minimize the tuple (-abs(b_eQTL/se_eQTL), BP, SNP, bim_index). "
    "Equivalently maximize |b_eQTL/se_eQTL|; ties in |z| broken by smaller BP, "
    "then lexicographically smaller SNP ID, then smaller 0-based .bim index."
)


@dataclass(frozen=True)
class SnpMeta:
    snp_id: str
    chrom: int
    bp: int
    a1: str
    a2: str


@dataclass
class ProbeSpec:
    probe_id: str
    chrom: int
    bp: int
    gene: str
    orientation: str
    role: str
    mode: str  # "cis" or "trans"
    theta: float  # exact SMR ratio for homogeneous probes; nominal for heterogeneity
    heterogeneous: bool
    z_eqtl_top: float = 0.0  # filled after summary construction


def fstr(value: float) -> str:
    """Deterministic shortest round-trip float formatting."""
    return repr(float(value))


def f32(value: float) -> float:
    """Round a Python float to IEEE-754 binary32 (SMR stores BESD b/se as float)."""
    return struct.unpack("<f", struct.pack("<f", float(value)))[0]


def normal01(rng: random.Random) -> float:
    """Standard normal draw via Box-Muller using only rng.random()."""
    u1 = rng.random()
    if u1 < 1.0e-12:
        u1 = 1.0e-12
    u2 = rng.random()
    return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


def is_cis(
    snp_chrom: int,
    snp_bp: int,
    probe_chrom: int,
    probe_bp: int,
    window_bp: int = CIS_WINDOW_BP,
) -> bool:
    return snp_chrom == probe_chrom and abs(snp_bp - probe_bp) <= window_bp


def make_balanced_blocks(indices: Sequence[int], n_snps_target: int = TARGET_BLOCK_SIZE) -> List[List[int]]:
    """Partition ordered SNP indices into balanced LD blocks without tiny tails."""
    n = len(indices)
    if n == 0:
        return []
    num_blocks = max(1, math.ceil(n / float(n_snps_target)))
    if num_blocks > 1 and n / float(num_blocks) < 6.0:
        num_blocks = max(1, n // 6)
    num_blocks = min(num_blocks, n)
    base, rem = divmod(n, num_blocks)
    blocks: List[List[int]] = []
    pos = 0
    for b in range(num_blocks):
        size = base + (1 if b < rem else 0)
        blocks.append(list(indices[pos : pos + size]))
        pos += size
    return blocks


def smr_max_abs_id(z_values: Sequence[float]) -> int:
    """Exact port of CommFunc::max_abs_id (ties within 1e-6 pick later index)."""
    idx = 0
    cmp_val = abs(z_values[0])
    for i in range(1, len(z_values)):
        tmp_val = abs(z_values[i])
        if cmp_val - tmp_val < 1.0e-6:
            cmp_val = tmp_val
            idx = i
    return idx


def rm_cor_sbat_indices(r_mat: List[List[float]], cutoff: float) -> List[int]:
    """Pure-Python port of SMR's rm_cor_sbat greedy removal indices (sorted)."""
    m = len(r_mat)
    edges: List[Tuple[int, int]] = []
    for i in range(1, m):
        for j in range(i):
            if abs(r_mat[i][j]) > cutoff:
                edges.append((j, i))
    degree: Dict[int, int] = {}
    for a, b in edges:
        degree[a] = degree.get(a, 0) + 1
        degree[b] = degree.get(b, 0) + 1
    removed = set()
    for a, b in edges:
        to_remove = a if degree[a] >= degree[b] else b
        removed.add(to_remove)
    return sorted(removed)


def dosage_column_stats(row: Sequence[Optional[int]]) -> Tuple[float, float, float, int]:
    """Return (A1 frequency, mean A1 dosage, centered SS over non-missing, n_called)."""
    vals = [float(g) for g in row if g is not None]
    n_called = len(vals)
    total = sum(vals)
    mean = total / n_called
    ss = sum((v - mean) * (v - mean) for v in vals)
    freq = total / (2.0 * n_called)
    return freq, mean, ss, n_called


def build_bed_bytes(dosages: List[List[Optional[int]]]) -> bytes:
    """Encode A1-dosage matrix (SNP-major) into PLINK SNP-major .bed bytes.

    PLINK 2-bit codes (low 2 bits of byte for first individual in group of 4):
      00 (0) = homozygous BIM allele1 (A1) -> A1 dosage 2
      01 (1) = missing -> None
      10 (2) = heterozygous -> A1 dosage 1
      11 (3) = homozygous BIM allele2 (A2) -> A1 dosage 0
    Unused trailing slots in each SNP's final byte are zeroed.
    """
    out = bytearray(b"\x6c\x1b\x01")
    for row in dosages:
        n_ind = len(row)
        n_bytes = (n_ind + 3) // 4
        buf = bytearray(n_bytes)
        for i, g in enumerate(row):
            if g is None:
                code = 1
            elif g == 2:
                code = 0
            elif g == 1:
                code = 2
            elif g == 0:
                code = 3
            else:
                raise ValueError(f"Invalid dosage value {g!r}; expected 0, 1, 2 or None")
            buf[i // 4] |= code << (2 * (i % 4))
        out.extend(buf)
    return bytes(out)


def decode_bed_rows(bed: bytes, n_ind: int, n_snp: int) -> List[List[Optional[int]]]:
    """Decode PLINK SNP-major .bed back to A1 dosages (used for self-check)."""
    if len(bed) < 3 or bed[:3] != b"\x6c\x1b\x01":
        raise ValueError("Invalid PLINK BED magic or SNP-major mode byte")
    bytes_per_snp = (n_ind + 3) // 4
    expected_len = 3 + n_snp * bytes_per_snp
    if len(bed) != expected_len:
        raise ValueError(f"BED size {len(bed)} != expected {expected_len}")
    code_to_g = {0: 2, 1: None, 2: 1, 3: 0}
    rows: List[List[Optional[int]]] = []
    for s in range(n_snp):
        offset = 3 + s * bytes_per_snp
        row: List[Optional[int]] = []
        for i in range(n_ind):
            byte_val = bed[offset + i // 4]
            code = (byte_val >> (2 * (i % 4))) & 3
            row.append(code_to_g[code])
        # Trailing padding bits in final byte must be zero.
        rem = n_ind % 4
        if rem and (bed[offset + bytes_per_snp - 1] >> (2 * rem)) != 0:
            raise ValueError(f"Non-zero trailing padding bits in BED SNP {s}")
        rows.append(row)
    return rows


def build_layout(
    n_ind: int,
    n_snps: int,
    n_probes: int,
    include_trans: bool,
) -> Tuple[List[SnpMeta], List[ProbeSpec], List[List[int]], List[int], int, int]:
    """Create SNP metadata, probe metadata, LD blocks, and layout indices.

    Returns (snps, probes, ld_blocks, cis_indices, causal_c_hint, trans_top_idx).
    trans_top_idx is -1 when include_trans is False.

    Layout (always sorted by chromosome then BP, matching .bim and manifest order):
      * cis SNPs on chr 1 (8 kb spacing; each LD block <= 12 SNPs spanning <= 88 kb
        so all block-pair LD values are stored by --make-bld --ld-wind 100).
      * when include_trans: trans LD SNPs on chr 2, targeted by a trans probe on
        chr 3 (true cross-chromosome trans).
      * background non-cis SNPs on chr 4 with null eQTL z-scores on every probe.
        These are kept in dense BESD but excluded from sparse BESD (non-cis and
        p_eQTL >> 1e-5), so dense BESD strictly contains more cells than sparse
        BESD while qfile-derived and ESD-derived sparse BESDs select identical
        cells.
    """
    n_bg = max(2, min(8, n_snps // 8))
    trans_count = 0
    trans_top_idx = -1
    if include_trans:
        trans_count = min(8, max(6, (n_snps - n_bg) // 5))
    cis_count = n_snps - n_bg - trans_count

    trans_start = cis_count
    bg_start = cis_count + trans_count
    snps: List[SnpMeta] = []
    for s in range(n_snps):
        pair = ALLELE_PAIRS[s % len(ALLELE_PAIRS)]
        a1, a2 = pair[0], pair[1]
        if s < trans_start:
            chrom = 1
            bp = CIS_START_BP + s * SNP_SPACING_BP
        elif s < bg_start:
            chrom = 2
            bp = 5_000_000 + (s - trans_start) * SNP_SPACING_BP
        else:
            chrom = 4
            bp = 2_000_000 + (s - bg_start) * SNP_SPACING_BP
        snps.append(SnpMeta(snp_id=f"rs{1000 + s}", chrom=chrom, bp=bp, a1=a1, a2=a2))

    cis_indices = list(range(cis_count))
    cis_blocks = make_balanced_blocks(cis_indices)
    ld_blocks: List[List[int]] = list(cis_blocks)
    if include_trans:
        trans_indices = list(range(trans_start, bg_start))
        trans_blocks = make_balanced_blocks(trans_indices)
        ld_blocks.extend(trans_blocks)
        trans_top_idx = trans_blocks[0][len(trans_blocks[0]) // 2]
    bg_indices = list(range(bg_start, n_snps))
    ld_blocks.extend(make_balanced_blocks(bg_indices))

    # Shared causal cis SNP c = central SNP of the first cis LD block.
    block0 = cis_blocks[0]
    c_hint = block0[len(block0) // 2]

    probes: List[ProbeSpec] = []
    used_probe_bp = set()
    offsets = (5_000, 35_000, -55_000, 80_000, -95_000, 115_000, -135_000, 150_000)
    for k in range(n_probes):
        is_last_trans = include_trans and k == n_probes - 1
        if is_last_trans:
            prb = ProbeSpec(
                probe_id=f"PROBE{k + 1}",
                chrom=3,
                bp=2_000_000,
                gene=f"GENE{k + 1}",
                orientation="+" if k % 2 == 0 else "-",
                role="trans_homogeneous",
                mode="trans",
                theta=0.5,
                heterogeneous=False,
            )
            probes.append(prb)
            continue

        if k == 0:
            theta = HOM_THETA_FIRST
            role = "strong_cis_homogeneous"
            hetero = False
        elif k == 1:
            theta = HET_NOMINAL_THETA
            role = "heterogeneity"
            hetero = True
        else:
            theta = HOM_THETA_CYCLE[(k - 2) % len(HOM_THETA_CYCLE)]
            role = "cis_homogeneous"
            hetero = False
        # Anchor probe_bp near shared causal SNP c so c is always central in cis.
        bp = snps[c_hint].bp + offsets[k % len(offsets)] + (k // len(offsets)) * 1_000
        if bp < 1:
            bp = snps[c_hint].bp + abs(offsets[k % len(offsets)]) + 1_000
        while bp in used_probe_bp:
            bp += 1_000
        used_probe_bp.add(bp)
        probes.append(
            ProbeSpec(
                probe_id=f"PROBE{k + 1}",
                chrom=1,
                bp=bp,
                gene=f"GENE{k + 1}",
                orientation="+" if k % 2 == 0 else "-",
                role=role,
                mode="cis",
                theta=theta,
                heterogeneous=hetero,
            )
        )
    return snps, probes, ld_blocks, cis_indices, c_hint, trans_top_idx


def simulate_dosages(
    rng: random.Random,
    n_ind: int,
    n_snps: int,
    ld_blocks: List[List[int]],
    rho_top_indices: Sequence[int],
) -> List[List[Optional[int]]]:
    """Simulate SNP-major dosage matrix with Gaussian-copula LD blocks and missing."""
    block_of = [0] * n_snps
    for b_idx, members in enumerate(ld_blocks):
        for s in members:
            block_of[s] = b_idx

    top_set = set(rho_top_indices)
    q_target = [0.0] * n_snps
    rho = [0.0] * n_snps
    t0 = [0.0] * n_snps
    t1 = [0.0] * n_snps
    nd = NormalDist()
    for s in range(n_snps):
        q = BASE_A1_FREQS[s % len(BASE_A1_FREQS)] + rng.uniform(-0.025, 0.025)
        q = min(0.48, max(0.10, q))
        r = rng.uniform(0.70, 0.86)
        if s in top_set:
            r = 0.88
        q_target[s] = q
        rho[s] = r
        # HWE thresholds: P(g=2)=q^2, P(g=1)=2q(1-q), P(g=0)=(1-q)^2 for A1 count.
        t0[s] = nd.inv_cdf((1.0 - q) * (1.0 - q))
        t1[s] = nd.inv_cdf(1.0 - q * q)

    latent = [[normal01(rng) for _ in range(n_ind)] for _ in ld_blocks]
    dosages: List[List[Optional[int]]] = [[0] * n_ind for _ in range(n_snps)]
    for s in range(n_snps):
        z_blk = latent[block_of[s]]
        r = rho[s]
        w = math.sqrt(1.0 - r * r)
        thr0 = t0[s]
        thr1 = t1[s]
        row: List[Optional[int]] = [0] * n_ind
        for i in range(n_ind):
            u = r * z_blk[i] + w * normal01(rng)
            row[i] = 2 if u > thr1 else (1 if u > thr0 else 0)
        dosages[s] = row

    for s in range(n_snps):
        row = dosages[s]
        for i in range(n_ind):
            if rng.random() < MISSING_RATE:
                row[i] = None

    # Deterministic MAF guard (no extra RNG draws): if finite-sample MAF drops
    # below 0.05, convert a minimal number of homozygotes to heterozygotes in
    # ascending individual index order until MAF >= 0.05. This preserves LD for
    # all other genotypes and keeps Freq strictly inside (0, 1).
    for s in range(n_snps):
        row = dosages[s]
        called_idx = [i for i in range(n_ind) if row[i] is not None]
        n_called = len(called_idx)
        if n_called == 0:
            raise RuntimeError(f"SNP {s} has no non-missing genotypes")
        total = sum(int(row[i]) for i in called_idx if row[i] is not None)
        min_minor_alleles = int(math.ceil(0.05 * 2.0 * n_called))
        if total < min_minor_alleles:
            need = min_minor_alleles - total
            for i in called_idx:
                if row[i] == 0 and need > 0:
                    row[i] = 1
                    need -= 1
        elif total > (2 * n_called - min_minor_alleles):
            need = total - (2 * n_called - min_minor_alleles)
            for i in called_idx:
                if row[i] == 2 and need > 0:
                    row[i] = 1
                    need -= 1
    return dosages


class CorrelationOracle:
    """On-demand memoized Pearson r of mean-imputed centered dosage rows.

    Avoids O(M^2) work for large SNP panels while returning exact pairwise r.
    """

    def __init__(self, centered: List[List[float]], norms: List[float]):
        self._centered = centered
        self._norms = norms
        self._cache: Dict[Tuple[int, int], float] = {}

    def __call__(self, a: int, b: int) -> float:
        if a == b:
            return 1.0
        key = (a, b) if a < b else (b, a)
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        i, j = key
        di, dj = self._centered[i], self._centered[j]
        dot = sum(x * y for x, y in zip(di, dj))
        val = dot / (self._norms[i] * self._norms[j])
        self._cache[key] = val
        return val


def compute_summary_and_validate(
    dosages: List[List[Optional[int]]],
    snps: List[SnpMeta],
    probes: List[ProbeSpec],
    ld_blocks: List[List[int]],
    c_idx: int,
    trans_top_idx: int,
    rng: random.Random,
) -> Optional[Dict]:
    """Build summary stats from G and verify statistical fixture invariants.

    Returns summary dictionary on success, None if candidate fails checks.
    Consumes a fixed number of RNG draws regardless of branch outcomes.
    """
    n_ind = len(dosages[0])
    n_snps = len(snps)
    n_probes = len(probes)

    # Fixed-count RNG draws for null z-scores (used only outside cis/LD windows).
    null_z_eqtl = [[rng.uniform(-2.0, 2.0) for _ in range(n_snps)] for _ in range(n_probes)]
    null_z_gwas = [rng.uniform(-2.0, 2.0) for _ in range(n_snps)]

    freqs: List[float] = []
    ss_list: List[float] = []
    centered: List[List[float]] = []
    norms: List[float] = []
    min_called = max(10, int(0.8 * n_ind))
    for s in range(n_snps):
        freq, mean, ss, n_called = dosage_column_stats(dosages[s])
        maf = min(freq, 1.0 - freq)
        if n_called < min_called or maf < 0.05 - 1.0e-12 or ss <= 0.0 or not (0.0 < freq < 1.0):
            return None
        freqs.append(freq)
        ss_list.append(ss)
        centered.append([(float(g) - mean) if g is not None else 0.0 for g in dosages[s]])
        norms.append(math.sqrt(ss))

    pair_r = CorrelationOracle(centered, norms)
    r_to_c = [pair_r(s, c_idx) for s in range(n_snps)]
    r_to_tr = (
        [pair_r(s, trans_top_idx) for s in range(n_snps)]
        if trans_top_idx >= 0
        else [0.0] * n_snps
    )

    se_e = [1.0 / math.sqrt(ss) for ss in ss_list]
    z_gwas: List[float] = []
    for s in range(n_snps):
        if trans_top_idx >= 0 and snps[s].chrom == snps[trans_top_idx].chrom:
            z_g = Z_GWAS_TRANS * r_to_tr[s]
        elif snps[s].chrom == snps[c_idx].chrom:
            z_g = Z_GWAS * r_to_c[s]
        else:
            z_g = null_z_gwas[s]
        z_gwas.append(z_g)
    se_g = [GWAS_SE_RATIO * se_e[s] for s in range(n_snps)]
    b_g = [z_gwas[s] * se_g[s] for s in range(n_snps)]
    p_g = [math.erfc(abs(b_g[s] / se_g[s]) / CHI2_1_DF_SCALE) for s in range(n_snps)]

    # Map probe to its designated top SNP candidate for layout blocks.
    # Probe 0 and homogeneous probes share causal SNP c. Heterogeneity probe uses
    # a strongly LD-correlated neighbor t_h != c in the same LD block as c.
    block_of_c: List[int] = []
    for members in ld_blocks:
        if c_idx in members:
            block_of_c = members
            break
    in_c_block = [False] * n_snps
    for s in block_of_c:
        in_c_block[s] = True
    trans_block_members: List[int] = []
    if trans_top_idx >= 0:
        for members in ld_blocks:
            if trans_top_idx in members:
                trans_block_members = members
                break
    in_trans_block = [False] * n_snps
    for s in trans_block_members:
        in_trans_block[s] = True

    pool = [s for s in block_of_c if s != c_idx and abs(r_to_c[s]) <= 0.80]
    if not pool:
        pool = [s for s in block_of_c if s != c_idx]
    pool.sort(key=lambda s: (-abs(r_to_c[s]), snps[s].bp, s))
    het_top_idx = pool[0] if pool else c_idx
    r_to_th = [pair_r(s, het_top_idx) for s in range(n_snps)]

    chi2_z_cutoff = NormalDist().inv_cdf(1.0 - P_HETERO_EQTL / 2.0)
    chi2_heidi_threshold = chi2_z_cutoff * chi2_z_cutoff

    probe_results: List[Dict] = []
    z_eqtl_matrix: List[List[float]] = []
    b_eqtl_matrix: List[List[float]] = []
    p_eqtl_matrix: List[List[float]] = []

    for k, prb in enumerate(probes):
        z_eqtl = [0.0] * n_snps
        perturbed_snps: List[int] = []
        perturbation_info: List[Dict] = []
        hetero_flag = prb.heterogeneous
        if prb.mode == "cis" and not prb.heterogeneous:
            theta = prb.theta
            z_scale = (Z_GWAS * GWAS_SE_RATIO) / theta
            for s in range(n_snps):
                # Only LD-block mates of c get the cis eQTL LD profile; other
                # cis SNPs and non-cis SNPs stay null (|z| <= 2), so HEIDI's
                # z-filtered candidate set lies inside a single <70 kb LD block.
                if in_c_block[s] and is_cis(snps[s].chrom, snps[s].bp, prb.chrom, prb.bp):
                    z = z_scale * r_to_c[s]
                else:
                    z = null_z_eqtl[k][s]
                if abs(z) < 1.0e-4:
                    z = 1.0e-4 if z >= 0.0 else -1.0e-4
                z_eqtl[s] = z
            designated_top = c_idx
            theta_for_record = theta

        elif prb.mode == "cis" and prb.heterogeneous:
            z_top_h = HET_Z_TOP
            z_base = [0.0] * n_snps
            for s in range(n_snps):
                if in_c_block[s] and is_cis(snps[s].chrom, snps[s].bp, prb.chrom, prb.bp):
                    z_base[s] = z_top_h * r_to_th[s]
                else:
                    z_base[s] = null_z_eqtl[k][s]
            z_eqtl = list(z_base)
            z_eqtl[het_top_idx] = z_top_h
            # Candidate secondary SNPs inside SMR's HEIDI LD r^2 window with the
            # top SNP (within the same local LD block); perturbed |z_e| below is
            # always in [3.8, 11.0] so they pass HEIDI's eQTL threshold cleanly.
            cand: List[int] = []
            for s in range(n_snps):
                if s == het_top_idx or not in_c_block[s]:
                    continue
                if not is_cis(snps[s].chrom, snps[s].bp, prb.chrom, prb.bp):
                    continue
                r2_top = r_to_th[s] * r_to_th[s]
                if (LD_R2_LOWER + 0.03) <= r2_top <= (LD_R2_UPPER - 0.10):
                    cand.append(s)
            cand.sort(key=lambda s: (-abs(r_to_th[s]), snps[s].bp, snps[s].snp_id, s))
            chosen: List[int] = []
            for s in cand:
                if all(abs(pair_r(s, t)) < 0.85 for t in chosen):
                    chosen.append(s)
                    if len(chosen) >= MAX_PERTURBED_SNPS:
                        break
            if len(chosen) < 4:
                return None

            # Deterministic candidate z grid within [3.8, 11.0] (both signs).
            z_lo = HET_PERTURB_Z_MIN_ABS
            z_hi = HET_PERTURB_Z_MAX_ABS
            n_grid = 24
            pos_grid = [z_lo + (z_hi - z_lo) * j / float(n_grid - 1) for j in range(n_grid)]
            z_candidates = [-z for z in reversed(pos_grid)] + pos_grid

            bxy_top_est = b_g[het_top_idx] / (z_top_h * se_e[het_top_idx])
            k_se = GWAS_SE_RATIO
            perturbed_set_info = []
            for s in chosen:
                u_g_s = b_g[s] / se_e[s]
                best_z = z_candidates[0]
                best_score = -1.0
                for zc in z_candidates:
                    r_c = u_g_s / zc
                    sd_c = math.sqrt(k_se * k_se + r_c * r_c) / abs(zc)
                    sd_top = math.sqrt(k_se * k_se + bxy_top_est * bxy_top_est) / z_top_h
                    z_dev = (r_c - bxy_top_est) / math.sqrt(sd_c * sd_c + sd_top * sd_top)
                    sc = z_dev * z_dev
                    if sc > best_score + 1.0e-12:
                        best_score = sc
                        best_z = zc
                z_eqtl[s] = best_z
                perturbed_snps.append(s)
                perturbed_set_info.append({"snp": snps[s].snp_id, "z_eqtl": best_z})

            for s in range(n_snps):
                if abs(z_eqtl[s]) < 1.0e-4:
                    z_eqtl[s] = 1.0e-4 if z_eqtl[s] >= 0.0 else -1.0e-4
            designated_top = het_top_idx
            theta_for_record = prb.theta  # nominal baseline theta
            perturbation_info = perturbed_set_info

        else:
            # Trans probe: eQTL LD profile around its trans causal SNP on chr 2.
            theta = prb.theta
            assert trans_top_idx >= 0
            z_scale = (Z_GWAS_TRANS * GWAS_SE_RATIO) / theta
            for s in range(n_snps):
                if in_trans_block[s]:
                    z = z_scale * r_to_tr[s]
                else:
                    z = null_z_eqtl[k][s]
                if abs(z) < 1.0e-4:
                    z = 1.0e-4 if z >= 0.0 else -1.0e-4
                z_eqtl[s] = z
            designated_top = trans_top_idx
            theta_for_record = theta

        b_eqtl = [z_eqtl[s] * se_e[s] for s in range(n_snps)]
        p_eqtl = [math.erfc(abs(b_eqtl[s] / se_e[s]) / CHI2_1_DF_SCALE) for s in range(n_snps)]

        if prb.mode == "cis":
            cands = [
                s
                for s in range(n_snps)
                if is_cis(snps[s].chrom, snps[s].bp, prb.chrom, prb.bp)
            ]
            min_cands = 4
        else:
            cands = list(range(n_snps))
            min_cands = 1
        if len(cands) < min_cands:
            return None

        top_idx = min(
            cands,
            key=lambda s: (-abs(b_eqtl[s] / se_e[s]), snps[s].bp, snps[s].snp_id, s),
        )
        if top_idx != designated_top:
            return None
        top_abs_z = abs(b_eqtl[top_idx] / se_e[top_idx])
        other_abs_z = [
            abs(b_eqtl[s] / se_e[s]) for s in cands if s != top_idx
        ]
        second_abs_z = max(other_abs_z) if other_abs_z else 0.0
        if second_abs_z > 0.85 * top_abs_z:
            return None

        # Simulate SMR fill_smr_wk + max_abs_id on float32 BESD beta/se values.
        smrwk_cis = list(cands)
        z_smr_cis = [f32(b_eqtl[s]) / f32(se_e[s]) for s in smrwk_cis]
        if smr_max_abs_id(z_smr_cis) != smrwk_cis.index(top_idx):
            return None
        if p_eqtl[top_idx] > P_SMR_CUTOFF or p_eqtl[top_idx] <= 0.0:
            return None

        # SMR delta-method Wald ratio at top SNP (non-overlapping samples).
        byzt, bxzt = b_g[top_idx], b_eqtl[top_idx]
        seyzt, sexzt = se_g[top_idx], se_e[top_idx]
        b_smr = byzt / bxzt
        se_smr = math.sqrt(
            (seyzt * seyzt * bxzt * bxzt + sexzt * sexzt * byzt * byzt)
            / (bxzt * bxzt * bxzt * bxzt)
        )
        chisq_smr = (b_smr / se_smr) * (b_smr / se_smr)
        p_smr = math.erfc(math.sqrt(chisq_smr / 2.0))

        # Simulate SMR's HEIDI SNP filtering pipeline (heidi_test_new) under
        # --bfile (double LD r) and --bld (--r and --r2 with float32 storage),
        # verifying identical surviving SNP sets (=> identical nsnp_HEIDI).
        if prb.mode == "cis":
            z_f32_cis = [f32(b_eqtl[s]) / f32(se_e[s]) for s in cands]

            def heidi_survivors(source: str) -> List[int]:
                sn_ids = [
                    i for i in range(len(cands))
                    if z_f32_cis[i] * z_f32_cis[i] - chi2_heidi_threshold > 1.0e-6
                ]
                if len(sn_ids) < M_HETERO_MIN:
                    return []
                if len(sn_ids) > MAX_NUM_LD:
                    sn_ids = sorted(sn_ids, key=lambda i: (-abs(z_f32_cis[i]), i))[:MAX_NUM_LD]
                z_sub = [z_f32_cis[i] for i in sn_ids]
                maxid_h_local = smr_max_abs_id(z_sub)
                top_h_idx = cands[sn_ids[maxid_h_local]]

                def ld_r2_val(a: int, b: int) -> float:
                    r = pair_r(a, b)
                    if source == "bfile":
                        return r * r
                    if source == "bld_r":
                        rf = f32(r)
                        return rf * rf
                    return f32(r * r)  # .bld --r2 stores float32 r^2

                kept: List[int] = []
                for loc, orig in enumerate(sn_ids):
                    s = cands[orig]
                    if loc == maxid_h_local:
                        kept.append(orig)
                    else:
                        r2 = ld_r2_val(s, top_h_idx)
                        # bfile uses strict r^2 bounds; ldInfo adds 1e-6 slack.
                        if source == "bfile":
                            ok_ld = LD_R2_LOWER < r2 < LD_R2_UPPER
                        else:
                            ok_ld = ((r2 - LD_R2_UPPER) < 1.0e-6 and r2 > LD_R2_LOWER)
                        if ok_ld:
                            kept.append(orig)
                if not kept:
                    return []

                # cor_calc C matrix (for .bld --r2 cor_calc uses sqrt(r2) >= 0).
                def c_entry(a: int, b: int) -> float:
                    if source == "bfile":
                        return pair_r(a, b)
                    if source == "bld_r":
                        return f32(pair_r(a, b))
                    return math.sqrt(f32(pair_r(a, b) ** 2))

                sub_r = [[c_entry(cands[i], cands[j]) for j in kept] for i in kept]
                rm_ids = rm_cor_sbat_indices(sub_r, math.sqrt(LD_R2_UPPER))
                rm_set = set(rm_ids)
                after_rm = [kept[idx] for idx in range(len(kept)) if idx not in rm_set]
                if len(after_rm) > OPT_HETERO_MAX:
                    after_rm_sorted = sorted(after_rm, key=lambda i: (-abs(z_f32_cis[i]), i))
                    after_rm = sorted(after_rm_sorted[:OPT_HETERO_MAX])
                return sorted(cands[i] for i in after_rm)

            heidi_surviving_snp_indices = heidi_survivors("bfile")
            surv_bld_r = heidi_survivors("bld_r")
            surv_bld_r2 = heidi_survivors("bld_r2")
            if not (heidi_surviving_snp_indices == surv_bld_r == surv_bld_r2):
                return None
            heidi_final_count = len(heidi_surviving_snp_indices)
            # Ensure all SNPs entering fetch_ld_by_id (z-filtered set) lie in one
            # contiguous span < 90 kb (< default 100 kb --ld-wind window).
            z_passing_bp = [
                snps[cands[i]].bp
                for i in range(len(cands))
                if z_f32_cis[i] * z_f32_cis[i] - chi2_heidi_threshold > 1.0e-6
            ]
            if not z_passing_bp or (max(z_passing_bp) - min(z_passing_bp)) >= 90_000:
                return None
            block_size_for_probe = len(block_of_c) if prb.mode == "cis" else len(cands)
            min_heidi_target = max(3, min(MIN_TARGET_HEIDI_SNPS, block_size_for_probe - 1))
            if heidi_final_count < min_heidi_target or heidi_final_count < M_HETERO_MIN:
                return None

            # Check homogeneous ratio constancy / heterogeneity strength on the
            # SNPs that SMR actually tests (top SNP and surviving HEIDI SNPs).
            checked_hom = set(heidi_surviving_snp_indices)
            checked_hom.add(top_idx)
            if not hetero_flag:
                max_dev = max(
                    abs(b_g[s] / b_eqtl[s] - theta_for_record) for s in checked_hom
                )
                # Allow tiny floating-point rounding only (float32 BESD ~1e-7 rel).
                max_dev_f32 = max(
                    abs(b_g[s] / f32(b_eqtl[s]) - theta_for_record) for s in checked_hom
                )
                if max_dev > 1.0e-12 or max_dev_f32 > 1.0e-4:
                    return None
            else:
                surv_set = set(heidi_surviving_snp_indices)
                pert_surv = [s for s in perturbed_snps if s in surv_set]
                if len(pert_surv) < 4:
                    return None
                # Conservative standardized deviation score on surviving SNPs.
                bxy_top = b_g[top_idx] / f32(b_eqtl[top_idx])
                bx_top = f32(b_eqtl[top_idx])
                sex_top = f32(se_e[top_idx])
                var_top = (
                    se_g[top_idx] * se_g[top_idx] * bx_top * bx_top
                    + sex_top * sex_top * b_g[top_idx] * b_g[top_idx]
                ) / (bx_top ** 4)
                score = 0.0
                for s in heidi_surviving_snp_indices:
                    if s == top_idx:
                        continue
                    bx = f32(b_eqtl[s])
                    sex = f32(se_e[s])
                    var_i = (
                        se_g[s] * se_g[s] * bx * bx + sex * sex * b_g[s] * b_g[s]
                    ) / (bx ** 4)
                    dev = b_g[s] / bx - bxy_top
                    score += (dev * dev) / max(var_i + var_top, 1.0e-12)
                if score < 100.0:
                    return None

        if prb.mode == "cis" and p_smr >= 1.0e-8:
            return None
        if prb.mode == "trans":
            # For trans fixture, verify ratio constancy on LD-informative trans SNPs.
            trans_cands = [
                s for s in range(n_snps)
                if snps[s].chrom == snps[trans_top_idx].chrom
                and abs(snps[s].bp - snps[trans_top_idx].bp) <= CIS_WINDOW_BP
                and abs(z_eqtl[s]) >= 1.0
            ]
            max_dev_tr = max(
                abs(b_g[s] / b_eqtl[s] - theta_for_record) for s in trans_cands
            )
            if max_dev_tr > 1.0e-12:
                return None

        z_eqtl_matrix.append(z_eqtl)
        b_eqtl_matrix.append(b_eqtl)
        p_eqtl_matrix.append(p_eqtl)
        top_bp = snps[top_idx].bp
        top_snp_info = {
            "index": k,
            "probe_id": prb.probe_id,
            "probe": prb.probe_id,
            "id": prb.probe_id,
            "chr": prb.chrom,
            "bp": prb.bp,
            "gene": prb.gene,
            "orientation": prb.orientation,
            "role": prb.role,
            "mode": prb.mode,
            "is_trans": prb.mode == "trans",
            "theta": float(theta_for_record),
            "nominal_theta": float(prb.theta),
            "heterogeneity": bool(hetero_flag),
            "top_snp": snps[top_idx].snp_id,
            "expected_top_snp": snps[top_idx].snp_id,
            "top_snp_chr": snps[top_idx].chrom,
            "top_snp_bp": top_bp,
            "top_snp_bim_index": top_idx,
            "top_eqtl_b": b_eqtl[top_idx],
            "top_eqtl_se": se_e[top_idx],
            "top_eqtl_z": b_eqtl[top_idx] / se_e[top_idx],
            "top_eqtl_p": p_eqtl[top_idx],
            "top_gwas_b": b_g[top_idx],
            "top_gwas_se": se_g[top_idx],
            "top_gwas_p": p_g[top_idx],
            "expected_smr_b": b_smr,
            "top_snp_smr_b": b_smr,
            "expected_smr_se": se_smr,
            "expected_smr_p": p_smr,
            "expected_smr_significant": bool(p_smr < P_SMR_CUTOFF),
            "expected_p_heidi_pass": (not hetero_flag) if prb.mode == "cis" else None,
            "n_cis_snps": len(smrwk_cis),
            "heidi_snps": int(heidi_final_count) if prb.mode == "cis" else 0,
            "n_perturbed_snps": len(perturbed_snps),
            "perturbed_snps": [snps[s].snp_id for s in perturbed_snps],
            "perturbation_detail": perturbation_info if hetero_flag else [],
            "esd_file": f"{ESD_DIR}/{prb.probe_id}.esd",
        }
        probe_results.append(top_snp_info)

    return {
        "freqs": freqs,
        "se_e": se_e,
        "se_gwas": se_g,
        "b_gwas": b_g,
        "p_gwas": p_g,
        "z_eqtl": z_eqtl_matrix,
        "b_eqtl": b_eqtl_matrix,
        "p_eqtl": p_eqtl_matrix,
        "probes": probe_results,
    }


def render_and_check_files(
    output_dir: str,
    n_ind: int,
    snps: List[SnpMeta],
    probes: List[ProbeSpec],
    dosages: List[List[Optional[int]]],
    summary: Dict,
    include_dosages_flag: bool,
    seed: int,
    include_trans: bool,
) -> Tuple[Dict[str, bytes], Dict]:
    """Serialize all outputs to bytes and cross-check consistency before return."""
    files: Dict[str, bytes] = {}
    freqs = summary["freqs"]
    freq_strs = [fstr(x) for x in freqs]
    se_e = summary["se_e"]
    b_g = summary["b_gwas"]
    se_g = summary["se_gwas"]
    p_g = summary["p_gwas"]
    b_eqtl = summary["b_eqtl"]
    p_eqtl = summary["p_eqtl"]

    # PLINK files.
    bed_bytes = build_bed_bytes(dosages)
    decoded = decode_bed_rows(bed_bytes, n_ind, len(snps))
    for s in range(len(snps)):
        if decoded[s] != dosages[s]:
            raise AssertionError(f"BED round-trip mismatch at SNP {s}")
        f_dec, _, _, _ = dosage_column_stats(decoded[s])
        if fstr(f_dec) != freq_strs[s]:
            raise AssertionError(f"BED-derived frequency mismatch at SNP {s}")

    fam_lines = [f"FAM{i + 1}\tIND{i + 1}\t0\t0\t0\t-9" for i in range(n_ind)]
    bim_lines = [
        f"{s.chrom}\t{s.snp_id}\t0\t{s.bp}\t{s.a1}\t{s.a2}" for s in snps
    ]
    files[BED_NAME] = bed_bytes
    files[BIM_NAME] = ("\n".join(bim_lines) + "\n").encode("utf-8")
    files[FAM_NAME] = ("\n".join(fam_lines) + "\n").encode("utf-8")

    # GWAS .ma (8 columns).
    gwas_lines = [GWAS_HEADER]
    for s, snp in enumerate(snps):
        b_s = fstr(b_g[s])
        se_s = fstr(se_g[s])
        p_s = fstr(math.erfc(abs(float(b_s) / float(se_s)) / CHI2_1_DF_SCALE))
        if p_s != fstr(p_g[s]):
            raise AssertionError("GWAS p formatting round-trip mismatch")
        gwas_lines.append(
            "\t".join(
                [
                    snp.snp_id,
                    snp.a1,
                    snp.a2,
                    freq_strs[s],
                    b_s,
                    se_s,
                    p_s,
                    str(n_ind),
                ]
            )
        )
    files[GWAS_MA_NAME] = ("\n".join(gwas_lines) + "\n").encode("utf-8")

    # Qfile (14 columns) and ESD (9 columns), sharing exact numeric strings.
    qfile_lines = [QFILE_HEADER]
    esd_rel_paths: Dict[str, str] = {}
    for k, prb in enumerate(probes):
        esd_lines = [ESD_HEADER]
        for s, snp in enumerate(snps):
            b_s = fstr(b_eqtl[k][s])
            se_s = fstr(se_e[s])
            p_s = fstr(
                math.erfc(abs(float(b_s) / float(se_s)) / CHI2_1_DF_SCALE)
            )
            if p_s != fstr(p_eqtl[k][s]):
                raise AssertionError("eQTL p formatting round-trip mismatch")
            esd_lines.append(
                "\t".join(
                    [
                        str(snp.chrom),
                        snp.snp_id,
                        str(snp.bp),
                        snp.a1,
                        snp.a2,
                        freq_strs[s],
                        b_s,
                        se_s,
                        p_s,
                    ]
                )
            )
            qfile_lines.append(
                "\t".join(
                    [
                        snp.snp_id,
                        str(snp.chrom),
                        str(snp.bp),
                        snp.a1,
                        snp.a2,
                        freq_strs[s],
                        prb.probe_id,
                        str(prb.chrom),
                        str(prb.bp),
                        prb.gene,
                        prb.orientation,
                        b_s,
                        se_s,
                        p_s,
                    ]
                )
            )
        rel_esd = f"{ESD_DIR}/{prb.probe_id}.esd"
        files[rel_esd] = ("\n".join(esd_lines) + "\n").encode("utf-8")
        esd_rel_paths[prb.probe_id] = rel_esd

    files[QFILE_NAME] = ("\n".join(qfile_lines) + "\n").encode("utf-8")

    # my.flist (7 columns: first six + PathOfEsd). SMR's read_probeinfolst opens
    # PathOfEsd verbatim relative to the smr process CWD (it does not resolve
    # relative to the flist location), so PathOfEsd is an absolute path.
    output_dir_abs = os.path.abspath(output_dir)
    flist_lines = [FLIST_HEADER]
    for prb in probes:
        flist_lines.append(
            "\t".join(
                [
                    str(prb.chrom),
                    prb.probe_id,
                    "0",
                    str(prb.bp),
                    prb.gene,
                    prb.orientation,
                    os.path.join(output_dir_abs, ESD_DIR, f"{prb.probe_id}.esd"),
                ]
            )
        )
    files[FLIST_NAME] = ("\n".join(flist_lines) + "\n").encode("utf-8")

    # Independent text checks of serialized rows.
    q_lines = files[QFILE_NAME].decode("utf-8").splitlines()
    if q_lines[0].split("\t") != QFILE_HEADER.split("\t"):
        raise AssertionError("Qfile header mismatch")
    expected_q_rows = len(snps) * len(probes)
    if len(q_lines) - 1 != expected_q_rows:
        raise AssertionError("Qfile row count mismatch")
    seen_pairs = set()
    for line in q_lines[1:]:
        cols = line.split("\t")
        if len(cols) != 14:
            raise AssertionError("Qfile row does not have 14 columns")
        pair = (cols[0], cols[6])
        if pair in seen_pairs:
            raise AssertionError(f"Duplicate (SNP, Probe) in qfile: {pair}")
        seen_pairs.add(pair)
        fq = float(cols[5])
        if not (0.0 < fq < 1.0):
            raise AssertionError("Qfile Freq out of range")
        b_val = float(cols[11])
        se_val = float(cols[12])
        p_val = float(cols[13])
        p_expected = math.erfc(abs(b_val / se_val) / CHI2_1_DF_SCALE)
        if p_val != p_expected:
            raise AssertionError("Qfile p not equal to erfc(|b/se|/sqrt(2))")

    for prb in probes:
        esd_lines = files[esd_rel_paths[prb.probe_id]].decode("utf-8").splitlines()
        if esd_lines[0].split("\t") != ESD_HEADER.split("\t"):
            raise AssertionError("ESD header mismatch")
        if len(esd_lines) - 1 != len(snps):
            raise AssertionError("ESD SNP row count mismatch")
        for line in esd_lines[1:]:
            cols = line.split("\t")
            if len(cols) != 9:
                raise AssertionError("ESD row does not have 9 columns")

    flist_check = files[FLIST_NAME].decode("utf-8").splitlines()
    if flist_check[0].split("\t") != FLIST_HEADER.split("\t"):
        raise AssertionError("Flist header mismatch")
    if len(flist_check) - 1 != len(probes):
        raise AssertionError("Flist row count mismatch")
    for line in flist_check[1:]:
        cols = line.split("\t")
        if len(cols) != 7 or not os.path.isabs(cols[6]):
            raise AssertionError("Flist PathOfEsd must be an absolute path with 7 columns")
        rel_esd = os.path.relpath(cols[6], output_dir_abs).replace(os.sep, "/")
        if rel_esd not in files:
            raise AssertionError("Flist PathOfEsd does not match an output ESD file")

    # Build manifest.
    total_cells = n_ind * len(snps)
    write_dosages = include_dosages_flag
    missing_total = sum(
        1 for row in dosages for g in row if g is None
    )
    chi2_z_cutoff = NormalDist().inv_cdf(1.0 - P_HETERO_EQTL / 2.0)

    snp_meta_json = []
    for s, snp in enumerate(snps):
        snp_meta_json.append(
            {
                "id": snp.snp_id,
                "chr": snp.chrom,
                "bp": snp.bp,
                "A1": snp.a1,
                "A2": snp.a2,
                "freq": freqs[s],
            }
        )

    probe_list = summary["probes"]
    file_hashes = {
        name: hashlib.sha256(data).hexdigest()
        for name, data in sorted(files.items())
    }
    manifest = {
        "format_version": 1,
        "seed": seed,
        "individuals": n_ind,
        "snps": len(snps),
        "probes": len(probes),
        "dimensions": {
            "individuals": n_ind,
            "snps": len(snps),
            "probes": len(probes),
        },
        "options": {
            "include_trans": include_trans,
            "include_dosages_effective": write_dosages,
            "cis_window_bp": CIS_WINDOW_BP,
            "gwas_se_ratio": GWAS_SE_RATIO,
            "missing_rate_target": MISSING_RATE,
        },
        "paths": {
            "bfile": BFILE_PREFIX,
            "bed": BED_NAME,
            "bim": BIM_NAME,
            "fam": FAM_NAME,
            "gwas_ma": GWAS_MA_NAME,
            "qfile": QFILE_NAME,
            "flist": FLIST_NAME,
            "esd_dir": ESD_DIR,
            "manifest": MANIFEST_NAME,
        },
        "dosage_allele": "A1",
        "dosage_layout": "SNP-major: dosages[snp_index][individual_index]; null = missing; A1 allele count in {0, 1, 2}",
        "freq_definition": "sum(A1 dosage over non-missing individuals) / (2 * non-missing count)",
        "dosages_included": write_dosages,
        "dosage_auto_max_cells": DOSAGE_AUTO_MAX_CELLS,
        "missing_genotypes": missing_total,
        "missing_fraction": missing_total / float(total_cells),
        "smr_reference_parameters": {
            "cis_itvl_kb": CIS_WINDOW_BP // 1000,
            "p_smr": P_SMR_CUTOFF,
            "p_hetero_eqtl": P_HETERO_EQTL,
            "heidi_eqtl_abs_z_cutoff": chi2_z_cutoff,
            "ld_r2_lower": LD_R2_LOWER,
            "ld_r2_upper": LD_R2_UPPER,
            "m_hetero": M_HETERO_MIN,
            "opt_hetero": OPT_HETERO_MAX,
            "top_snp_selection": "SMR default (opt_slct_flag=false): max_abs_id(b_eQTL/se_eQTL) over cis SNPs",
        },
        "snp": snp_meta_json,
        "probe": probe_list,
        "truth": {
            "top_snp_rule": TOP_SNP_RULE_TEXT,
            "cis_window_bp": CIS_WINDOW_BP,
            "theta_definition": (
                "For homogeneous probes b_g == theta * b_eQTL on all LD-block "
                "cis SNPs tested by SMR/HEIDI (top SNP and all HEIDI-filtered "
                "SNPs, giving exact b_SMR = theta and homogeneous HEIDI ratios). "
                "For the heterogeneity probe, theta is the nominal baseline SMR "
                "ratio parameter; non-top eQTL z-scores are perturbed so per-SNP "
                "b_GWAS/b_eQTL ratios differ from the top-SNP ratio. "
                "top_snp_smr_b / expected_smr_b gives the actual SMR ratio at "
                "expected top_snp."
            ),
            "path_convention": (
                "my.flist PathOfEsd entries are absolute paths to esd/<probe_id>.esd "
                "(SMR opens PathOfEsd relative to process CWD). Keys of file_hashes, "
                "paths, and probe esd_file fields are relative to output-dir."
            ),
            "probes": probe_list,
        },
        "file_hashes": file_hashes,
    }
    if write_dosages:
        manifest["dosages"] = [
            [None if g is None else int(g) for g in row] for row in dosages
        ]

    manifest_bytes = (
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode("utf-8")
    files[MANIFEST_NAME] = manifest_bytes
    return files, manifest


def generate(output_dir: str, seed: int, n_ind: int, n_snps: int, n_probes: int, include_trans: bool, dosages_mode: Optional[str]) -> Dict:
    """Generate and write a deterministic fixture set; return manifest dict."""
    rng = random.Random(seed)
    snps, probes, ld_blocks, _cis_indices, c_hint, trans_top_idx = build_layout(
        n_ind, n_snps, n_probes, include_trans
    )

    top_hint_set = {c_hint}
    if trans_top_idx >= 0:
        top_hint_set.add(trans_top_idx)

    summary: Optional[Dict] = None
    dosages: List[List[Optional[int]]] = []
    for _attempt in range(MAX_GENOTYPE_ATTEMPTS):
        candidate_g = simulate_dosages(
            rng, n_ind, n_snps, ld_blocks, sorted(top_hint_set)
        )
        candidate_summary = compute_summary_and_validate(
            candidate_g,
            snps,
            probes,
            ld_blocks,
            c_hint,
            trans_top_idx,
            rng,
        )
        if candidate_summary is not None:
            dosages = candidate_g
            summary = candidate_summary
            break

    if summary is None:
        raise RuntimeError(
            "Failed to simulate a genotype matrix satisfying all fixture "
            f"invariants within {MAX_GENOTYPE_ATTEMPTS} attempts "
            f"(seed={seed}, individuals={n_ind}, snps={n_snps}, probes={n_probes})."
        )

    total_cells = n_ind * n_snps
    if dosages_mode == "always":
        include_dosages_flag = True
    elif dosages_mode == "never":
        include_dosages_flag = False
    else:
        include_dosages_flag = total_cells <= DOSAGE_AUTO_MAX_CELLS

    files, manifest = render_and_check_files(
        output_dir,
        n_ind,
        snps,
        probes,
        dosages,
        summary,
        include_dosages_flag,
        seed,
        include_trans,
    )

    # Write all payload files then manifest.json.
    os.makedirs(output_dir, exist_ok=True)
    for rel_path in sorted(files.keys()):
        full_path = os.path.join(output_dir, rel_path)
        parent = os.path.dirname(full_path)
        if parent:
            os.makedirs(parent, exist_ok=True)
        with open(full_path, "wb") as fh:
            fh.write(files[rel_path])

    # Re-verify file hashes from disk and manifest hash self-consistency.
    for rel_path, expected_sha in manifest["file_hashes"].items():
        with open(os.path.join(output_dir, rel_path), "rb") as fh:
            actual_sha = hashlib.sha256(fh.read()).hexdigest()
        if actual_sha != expected_sha:
            raise AssertionError(f"SHA-256 mismatch after writing {rel_path}")

    return manifest


def positive_int(value: str) -> int:
    try:
        ivalue = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"expected integer, got {value!r}") from exc
    if ivalue <= 0:
        raise argparse.ArgumentTypeError(f"expected positive integer, got {ivalue}")
    return ivalue


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Generate deterministic synthetic PLINK + GWAS + eQTL SMR/HEIDI test fixture."
    )
    parser.add_argument("--output-dir", required=True, help="Output directory to create/populate.")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help=f"PRNG seed (default: {DEFAULT_SEED}).")
    parser.add_argument(
        "--individuals", type=positive_int, default=DEFAULT_INDIVIDUALS,
        help=f"Number of individuals in reference panel (default: {DEFAULT_INDIVIDUALS}).",
    )
    parser.add_argument(
        "--snps", type=positive_int, default=DEFAULT_SNPS,
        help=f"Total number of SNPs (default: {DEFAULT_SNPS}).",
    )
    parser.add_argument(
        "--probes", type=positive_int, default=DEFAULT_PROBES,
        help=f"Number of probes (default: {DEFAULT_PROBES}).",
    )
    parser.add_argument(
        "--include-trans", action="store_true",
        help="Make the last probe a cross-chromosome trans probe (requires --snps >= 24, --probes >= 2).",
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--include-dosages", dest="dosages_mode", action="store_const", const="always",
        help=f"Always include SNP-major dosages in manifest.json (default: only when individuals*snps <= {DOSAGE_AUTO_MAX_CELLS}).",
    )
    group.add_argument(
        "--no-include-dosages", dest="dosages_mode", action="store_const", const="never",
        help="Never include dosages in manifest.json.",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.individuals < 16:
        parser.error("--individuals must be >= 16 for stable LD/HEIDI statistics")
    if args.snps < 8:
        parser.error("--snps must be >= 8")
    if args.include_trans and (args.snps < 24 or args.probes < 2):
        parser.error("--include-trans requires --snps >= 24 and --probes >= 2")

    manifest = generate(
        output_dir=args.output_dir,
        seed=args.seed,
        n_ind=args.individuals,
        n_snps=args.snps,
        n_probes=args.probes,
        include_trans=args.include_trans,
        dosages_mode=args.dosages_mode,
    )
    n_files = len(manifest["file_hashes"]) + 1
    print(
        f"Wrote {n_files} deterministic files to {args.output_dir} "
        f"(individuals={manifest['individuals']}, snps={manifest['snps']}, "
        f"probes={manifest['probes']}, seed={manifest['seed']})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
