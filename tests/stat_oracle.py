#!/usr/bin/env python3
"""Independent Python-standard-library statistical oracle for SMR and HEIDI.

All floating-point arithmetic is IEEE-754 binary64 (Python ``float``). The only
explicit float32 rounding is ``f32()``, used to model the float32 storage format of
BESD beta/SE cells and .bld LD floats after reading exact generator values.

Statistical layers in this module
---------------------------------
1. Pure linear algebra (Cholesky, solve, inverse, Jacobi eigenvalues) and special
   functions (regularized incomplete gamma, chi-square survival/quantile).
2. LD: Pearson r and r^2 on A1 dosages with mean imputation of missing genotypes
   (documented in ``centered_imputed_dosage``).
3. SMR Wald ratio, delta-method SE, chi-square(1) survival p-value, and top-SNP
   selection rules.
4. HEIDI has two deliberately separate implementations:
   * ``heidi_residual_test`` and ``heidi_ratio_quadratic_test``: standard published
     formulas (Zhu et al. 2016, Nat Genet 48:481-487) using quadratic forms
     ``T = d' V^-1 d`` and the exact chi-square(df=m-1) survival function.
   * ``heidi_cpp_core`` plus the selection helpers: the exact algorithmic pipeline
     implemented by SMR's C++ code (which deviates from those published formulas in
     specific, documented ways). Every deviation from the published formula that
     we follow for byte/numeric compatibility is marked with a
     ``# C++ convention:`` comment. Comparing layer (4)'s p-value to SMR and
     reporting its discrepancy with the published-formula p-values is a
     first-class part of the regression suite.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import struct
from typing import Callable, Dict, List, Optional, Sequence, Tuple

# Default SMR parameters (documented in SMR.cpp / Zhu et al. 2016).
DEFAULT_P_SMR = 5.0e-8
DEFAULT_P_HEIDI = 1.5654e-3
DEFAULT_LD_LOWER = 0.05
DEFAULT_LD_UPPER = 0.9
DEFAULT_M_MIN = 3
DEFAULT_M_MAX = 20
DEFAULT_CIS_WINDOW_BP = 2_000_000
DEFAULT_REST_P = 1.0e-5
MAX_NUM_LD = 500

Matrix = List[List[float]]
Vector = List[float]


# ---------------------------------------------------------------------------
# Scalar helpers and special functions
# ---------------------------------------------------------------------------

def f32(value: float) -> float:
    """Round a float64 to IEEE-754 binary32 and return it as float64."""
    return struct.unpack("<f", struct.pack("<f", float(value)))[0]


def regularized_gamma_p(a: float, x: float) -> float:
    """Lower regularized incomplete gamma P(a, x) via series / continued fraction."""
    if a <= 0.0:
        raise ValueError("a must be positive")
    if x <= 0.0:
        return 0.0
    log_g = math.lgamma(a)
    if x < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) <= abs(total) * 1.0e-15:
                break
        p_val = total * math.exp(-x + a * math.log(x) - log_g)
        return min(1.0, max(0.0, p_val))
    return 1.0 - regularized_gamma_q(a, x)


def regularized_gamma_q(a: float, x: float) -> float:
    """Upper regularized incomplete gamma Q(a, x) = P(chi2(2a) > 2x)."""
    if a <= 0.0:
        raise ValueError("a must be positive")
    if x <= 0.0:
        return 1.0
    log_g = math.lgamma(a)
    if x < a + 1.0:
        # 1 - P(a, x), computed directly when P is not too close to 1 for accuracy.
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) <= abs(total) * 1.0e-15:
                break
        p_val = total * math.exp(-x + a * math.log(x) - log_g)
        return min(1.0, max(0.0, 1.0 - p_val))
    tiny = 1.0e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 10000):
        an = -float(i) * (float(i) - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) <= 1.0e-15:
            break
    q_val = math.exp(-x + a * math.log(x) - log_g) * h
    return min(1.0, max(0.0, q_val))


def chisq_sf(x: float, df: float) -> float:
    """Survival function P(chi2(df) > x), df > 0, x >= 0."""
    if df <= 0.0:
        raise ValueError("df must be positive")
    if x < 0.0:
        return 1.0
    return regularized_gamma_q(df / 2.0, x / 2.0)


def chisq_cdf(x: float, df: float) -> float:
    """CDF P(chi2(df) <= x)."""
    if df <= 0.0:
        raise ValueError("df must be positive")
    if x <= 0.0:
        return 0.0
    return regularized_gamma_p(df / 2.0, x / 2.0)


def chisq_ppf(p_upper: float, df: float) -> float:
    """Upper-tail quantile: smallest x with chisq_sf(x, df) <= p_upper (bisection)."""
    if not (0.0 < p_upper < 1.0):
        if p_upper >= 1.0:
            return 0.0
        raise ValueError("p_upper must be in (0, 1)")
    lo = 0.0
    hi = max(df, 1.0)
    while chisq_sf(hi, df) > p_upper and hi < 1.0e12:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if chisq_sf(mid, df) > p_upper:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1.0e-13 * hi:
            break
    return 0.5 * (lo + hi)


def _gammln_nr(xx: float) -> float:
    """Port of StatFunc::gammln (Numerical Recipes 6-coefficient Lanczos approx)."""
    cof = (76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155,
           0.1208650973866179e-2, -0.5395239384953e-5)
    x = xx
    tmp = x + 5.5
    tmp -= (x + 0.5) * math.log(tmp)
    ser = 1.000000000190015
    y = x
    for c in cof:
        y += 1.0
        ser += c / y
    return -tmp + math.log(2.5066282746310005 * ser / x)


def _gammp_nr(a: float, x: float) -> float:
    """Port of StatFunc::gammp (gser with Eps=1e-8, gcf with EPS=double eps)."""
    if x < 0.0 or a <= 0.0:
        raise ValueError("Invalid arguments in routine gammp")
    gln = _gammln_nr(a)
    if x < a + 1.0:
        if x <= 0.0:
            return 0.0
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(500):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1.0e-8:
                break
        gamser = total * math.exp(-x + a * math.log(x) - gln)
        return gamser
    eps = 2.220446049250313e-16
    fpmin = 2.2250738585072014e-308 / eps
    b = x + 1.0 - a
    c = 1.0 / fpmin
    d = 1.0 / b
    h = d
    for i in range(1, 101):
        an = -float(i) * (float(i) - a)
        b += 2.0
        d = an * d + b
        if abs(d) < fpmin:
            d = fpmin
        c = b + an / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) <= eps:
            break
    gammcf = math.exp(-x + a * math.log(x) - gln) * h
    return 1.0 - gammcf


def chi_val_cpp(prob: float, df: float = 1.0) -> float:
    """SMR's StatFunc::chi_val upper-tail chi-square threshold (random-walk bisect).

    # C++ convention: chi_prob(df, x) is computed as `1 - gammp_nr(df/2, x/2)` where
    # gammp_nr uses Eps=1e-8 and NR Lanczos gammln. Subtracting gammp_nr from 1.0
    # catastrophically cancels for tiny upper-tail probabilities: below ~1e-16 the
    # returned `chi_prob` quantizes to multiples of 2^-53 (or 0.0). Consequently for
    # --peqtl-heidi values such as 1e-40, SMR's actual z^2 threshold saturates near
    # chi2 ~ 37 instead of the true chi-square(1) quantile (~165). The independent
    # exact quantile chisq_ppf is validated separately above; SMR's HEIDI selection
    # threshold follows this documented C++ convention.
    """
    def chi_prob(x: float) -> float:
        return 1.0 - _gammp_nr(df * 0.5, x * 0.5)

    walk = 100.0
    chi_val = 100.0
    way = 0.0
    prob_buf = chi_prob(chi_val)
    if abs(prob_buf - prob) < 1.0e-8:
        return chi_val
    if prob_buf > prob:
        preway = way = 1.0
        chi_val += walk
    else:
        preway = way = -1.0
        chi_val -= walk
    for _ in range(100000):
        prob_buf = chi_prob(chi_val)
        way = 1.0 if prob_buf > prob else -1.0
        if abs(preway - way) > 1.0e-8:
            walk *= 0.5
        chi_val += walk * way
        preway = way
        if walk < 1.0e-8:
            break
    return chi_val


def norm_sf(x: float) -> float:
    """Exact standard normal survival function via complementary error function."""
    return 0.5 * math.erfc(x / math.sqrt(2.0))


def norm_sf_cpp(x: float) -> float:
    """C++ StatFunc::pnorm port (Zelen-Severo polynomial, 2.50662827463 denominator).

    # C++ convention: SMR's saddlepoint tail uses this polynomial approximation
    # instead of the exact normal survival function. In the far tail (e.g. x=11.425)
    # its relative deviation from 0.5*erfc(x/sqrt(2)) is ~2.8%, and reproducing
    # SMR's p_HEIDI numbers requires following it (documented, not tuned).
    """
    z = -x if x > 0.0 else x
    sqrt2pi = 2.50662827463
    t0 = 1.0 / (1.0 + 0.2316419 * abs(z))
    z1 = math.exp(-0.5 * z * z) / sqrt2pi
    p0 = z1 * t0 * (
        0.31938153
        + t0 * (-0.356563782 + t0 * (1.781477937 + t0 * (-1.821255978 + 1.330274429 * t0)))
    )
    return p0 if x >= 0.0 else 1.0 - p0


# ---------------------------------------------------------------------------
# Dense linear algebra (self-contained, matrices up to ~30x30)
# ---------------------------------------------------------------------------

def identity(n: int) -> Matrix:
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


def transpose(a: Sequence[Sequence[float]]) -> Matrix:
    if not a:
        return []
    return [list(col) for col in zip(*a)]


def dot(x: Sequence[float], y: Sequence[float]) -> float:
    return sum(a * b for a, b in zip(x, y))


def mat_vec(a: Sequence[Sequence[float]], x: Sequence[float]) -> Vector:
    return [dot(row, x) for row in a]


def mat_mul(a: Sequence[Sequence[float]], b: Sequence[Sequence[float]]) -> Matrix:
    bt = transpose(b)
    return [[dot(row, col) for col in bt] for row in a]


def cholesky(a: Sequence[Sequence[float]]) -> Matrix:
    """Lower-triangular Cholesky factor L with L L^T = A (SPD input)."""
    n = len(a)
    low = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = a[i][j] - dot(low[i][:j], low[j][:j])
            if i == j:
                if s <= 0.0:
                    raise ValueError(f"Matrix not positive definite at pivot {i}: {s}")
                low[i][j] = math.sqrt(s)
            else:
                low[i][j] = s / low[j][j]
    return low


def cholesky_solve(a: Sequence[Sequence[float]], b: Sequence[float]) -> Vector:
    """Solve A x = b for SPD A via Cholesky forward/back substitution."""
    low = cholesky(a)
    n = len(low)
    y = [0.0] * n
    for i in range(n):
        y[i] = (b[i] - dot(low[i][:i], y[:i])) / low[i][i]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = sum(low[k][i] * x[k] for k in range(i + 1, n))
        x[i] = (y[i] - s) / low[i][i]
    return x


def invert_spd(a: Sequence[Sequence[float]]) -> Matrix:
    """Inverse of SPD matrix via Cholesky solves against unit basis vectors."""
    n = len(a)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(cholesky_solve(a, e))
    return transpose(cols)


def solve_linear(a: Sequence[Sequence[float]], b: Sequence[float]) -> Vector:
    """Gaussian elimination with partial pivoting for general non-singular A."""
    n = len(a)
    m = [list(row) + [b[i]] for i, row in enumerate(a)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(m[r][col]))
        if abs(m[piv][col]) < 1.0e-30:
            raise ValueError("Singular matrix in solve_linear")
        m[col], m[piv] = m[piv], m[col]
        div = m[col][col]
        m[col] = [v / div for v in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0.0:
                f = m[r][col]
                m[r] = [vr - f * vc for vr, vc in zip(m[r], m[col])]
    return [m[i][n] for i in range(n)]


def invert(a: Sequence[Sequence[float]]) -> Matrix:
    n = len(a)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(solve_linear(a, e))
    return transpose(cols)


def symmetric_eigenvalues(a: Sequence[Sequence[float]]) -> Vector:
    """Eigenvalues of a real symmetric matrix by cyclic Jacobi rotations."""
    n = len(a)
    work = [list(row) for row in a]
    if n <= 1:
        return [work[0][0]] if n == 1 else []
    for _ in range(100 * n * n):
        p, q = 0, 1
        off_max = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(work[i][j]) > off_max:
                    off_max = abs(work[i][j])
                    p, q = i, j
        if off_max <= 1.0e-15:
            break
        app, aqq, apq = work[p][p], work[q][q], work[p][q]
        theta = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(theta), math.sin(theta)
        # Apply J^T A J using explicit two-index updates to preserve symmetry.
        for k in range(n):
            if k != p and k != q:
                akp, akq = work[k][p], work[k][q]
                work[k][p] = work[p][k] = c * akp - s * akq
                work[k][q] = work[q][k] = s * akp + c * akq
        work[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        work[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        work[p][q] = work[q][p] = 0.0
    return sorted(work[i][i] for i in range(n))


# ---------------------------------------------------------------------------
# Kuonen saddlepoint approximation (pchisqsum) following SMR's StatFunc.cpp
# ---------------------------------------------------------------------------

def _cgf(zeta: float, lam: Sequence[float]) -> float:
    return -0.5 * sum(math.log(1.0 - 2.0 * zeta * li) for li in lam)


def _cgf_first(zeta: float, lam: Sequence[float]) -> float:
    return sum(li / (1.0 - 2.0 * zeta * li) for li in lam)


def _cgf_second(zeta: float, lam: Sequence[float]) -> float:
    return 2.0 * sum((li * li) / ((1.0 - 2.0 * zeta * li) ** 2) for li in lam)


def _brent_kp_root(lam: Sequence[float], x: float, lower: float, upper: float) -> float:
    """Port of StatFunc::Brents_Kp_min_x with C++ errorTol=1e-8."""
    a, b = lower, upper
    fa = _cgf_first(a, lam) - x
    fb = _cgf_first(b, lam) - x
    if fa * fb >= 0.0:
        return a if fa < fb else b
    c = a
    fc = fa
    d = 1.7976931348623157e308
    mflag = True
    for _ in range(1000):
        if fb == 0.0 or abs(a - b) <= 1.0e-8:
            break
        if fa != fc and fb != fc:
            s = (
                a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
            )
        else:
            s = b - fb * (b - a) / (fb - fa)
        tmp2 = (3.0 * a + b) / 4.0
        if (
            not ((tmp2 < s < b) or (b < s < tmp2))
            or (mflag and abs(s - b) >= abs(b - c) / 2.0)
            or ((not mflag) and abs(s - b) >= abs(c - d) / 2.0)
        ):
            s = 0.5 * (a + b)
            mflag = True
        else:
            if (mflag and abs(b - c) < 1.0e-8) or ((not mflag) and abs(c - d) < 1.0e-8):
                s = 0.5 * (a + b)
                mflag = True
            else:
                mflag = False
        fs = _cgf_first(s, lam) - x
        d = c
        c = b
        fc = fb
        if fa * fs < 0.0:
            b = s
            fb = fs
        else:
            a = s
            fa = fs
        if abs(fa) < abs(fb):
            a, b = b, a
            fa, fb = fb, fa
    else:
        return upper + 10.0
    return b


def _psadd_cpp(
    x_value: float,
    lambdas: Sequence[float],
    normal_sf: Callable[[float], float] = norm_sf_cpp,
) -> float:
    """Port of StatFunc::psadd (returns 2.0 sentinel on numerical fallback)."""
    d = max(lambdas)
    if d <= 0.0:
        return 2.0
    lam = [li / d for li in lambdas]
    x = x_value / d
    m = min(lam)
    if m < 0.0:
        lmin = 0.499995 / m
    elif x > sum(lam):
        lmin = -0.01
    else:
        lmin = -0.5 * len(lam) / x
    lmax = 0.499995 / max(lam)
    hatzeta = _brent_kp_root(lam, x, lmin, lmax)
    if hatzeta > lmax + 9.0:
        return 2.0
    try:
        sign = -1.0 if hatzeta < 0.0 else 1.0
        w = sign * math.sqrt(2.0 * (hatzeta * x - _cgf(hatzeta, lam)))
        v = hatzeta * math.sqrt(_cgf_second(hatzeta, lam))
        if abs(hatzeta) < 1.0e-4:
            return 2.0
        return normal_sf(w + math.log(v / w) / w)
    except (ValueError, ZeroDivisionError):
        # C++ floating-point math yields NaN here (and NaN > 1.0 is false below).
        return float("nan")


def _psatt_cpp(x: float, lambdas: Sequence[float]) -> float:
    """Port of StatFunc::psatt (Satterthwaite moment-match fallback)."""
    s = sum(lambdas)
    if abs(s) < 2.220446049250313e-16:  # CommFunc::FloatEqual (FloatErr = eps)
        return 2.0
    sq_sum = dot(lambdas, lambdas)
    a_mom = sq_sum / s
    b_mom = (s * s) / sq_sum
    return chisq_sf(x / a_mom, b_mom)


def pchisqsum_cpp(
    x_value: float,
    lambdas: Sequence[float],
    normal_sf: Callable[[float], float] = norm_sf_cpp,
) -> float:
    """SMR's pchisqsum(x, lambda): psadd saddlepoint with psatt fallback when > 1.

    # C++ convention: uses Brent tolerance 1e-8, factor 0.499995, |zeta|<1e-4 cutoff
    # returning 2.0, C++ A&S norm_sf_cpp for the normal tail, and psatt fallback for
    # ANY psadd value > 1.0 (including the 2.0 sentinel). The sentinel-to-psatt
    # fallback is essential for near-zero statistics on homogeneous probes.
    """
    pval = _psadd_cpp(x_value, lambdas, normal_sf)
    if pval > 1.0:
        pval = _psatt_cpp(x_value, lambdas)
    return pval


# ---------------------------------------------------------------------------
# LD from dosages: Pearson r / r^2 with documented mean imputation
# ---------------------------------------------------------------------------

def dosage_frequency(dosage_row: Sequence[Optional[float]]) -> float:
    """A1 allele frequency = sum(A1 dosage) / (2 * number of non-missing calls)."""
    called = [float(g) for g in dosage_row if g is not None]
    if not called:
        raise ValueError("SNP has no non-missing genotypes")
    return sum(called) / (2.0 * len(called))


def pearson_ld(dosage_a: Sequence[Optional[float]], dosage_b: Sequence[Optional[float]]) -> Tuple[float, float]:
    """Pearson r and r^2 between two SNP dosage rows (mean-imputed, see centered_imputed_dosage)."""
    ca = centered_imputed_dosage(dosage_a)
    cb = centered_imputed_dosage(dosage_b)
    na = math.sqrt(dot(ca, ca))
    nb = math.sqrt(dot(cb, cb))
    r = dot(ca, cb) / (na * nb)
    return r, r * r


def centered_imputed_dosage(dosage_row: Sequence[Optional[float]]) -> Vector:
    """Mean-imputation convention for LD:

    Each SNP's mean is computed over its non-missing individuals only. Missing
    entries are imputed to that SNP mean, and every entry is then centered by the
    same mean (so imputed entries have centered value 0.0 and the imputed vector's
    mean equals the non-missing mean). Pearson r of imputed vectors is therefore
    sum(x_c * y_c) / sqrt(sum(x_c^2) * sum(y_c^2)).
    """
    called = [float(g) for g in dosage_row if g is not None]
    if not called:
        raise ValueError("SNP has no non-missing genotypes")
    mean_g = sum(called) / len(called)
    return [(float(g) - mean_g) if g is not None else 0.0 for g in dosage_row]


class DosageLD:
    """Cached pairwise Pearson r on mean-imputed A1 dosages for fixture SNPs."""

    def __init__(self, snp_ids: Sequence[str], dosage_rows: Sequence[Sequence[Optional[float]]]):
        self.snp_ids = list(snp_ids)
        self.index_of = {sid: i for i, sid in enumerate(self.snp_ids)}
        self.centered = [centered_imputed_dosage(row) for row in dosage_rows]
        self.norms = [math.sqrt(dot(c, c)) for c in self.centered]
        self._cache: Dict[Tuple[int, int], float] = {}

    def r_index(self, i: int, j: int) -> float:
        if i == j:
            return 1.0
        key = (i, j) if i < j else (j, i)
        val = self._cache.get(key)
        if val is None:
            a, b = key
            val = dot(self.centered[a], self.centered[b]) / (self.norms[a] * self.norms[b])
            self._cache[key] = val
        return val

    def r(self, snp_a: str, snp_b: str) -> float:
        return self.r_index(self.index_of[snp_a], self.index_of[snp_b])


class LDSource:
    """LD accessor modeling how SMR reads LD from --bfile vs --bld (--r / --r2)."""

    def __init__(self, dosage_ld: DosageLD, kind: str = "bfile"):
        if kind not in ("bfile", "bld_r", "bld_r2"):
            raise ValueError(f"Unknown LD source kind {kind}")
        self.dosage_ld = dosage_ld
        self.kind = kind
        self.indicator = 0 if kind in ("bfile", "bld_r") else 1

    def r_for_cov(self, snp_a: str, snp_b: str) -> float:
        """LD entry C_ij used by cor_calc in the retained-SNP covariance matrix."""
        r = self.dosage_ld.r(snp_a, snp_b)
        if self.kind == "bfile":
            return r
        # .bld stores float32 values (f32(r) for --r, f32(r^2) for --r2).
        raw = f32(r) if self.indicator == 0 else f32(r * r)
        if self.indicator == 0:
            return raw
        # C++ convention: cor_calc(ldInfo...) (smr_heidi.cpp:316) applies sqrt(raw_ld)
        # for --r2 files WITHOUT taking a sign from r, so C_ij = +sqrt(f32(r^2)) is
        # non-negative for off-diagonal pairs (loses negative LD sign).
        return math.sqrt(raw)

    def r2_to_top_filter(self, snp: str, top_snp: str) -> float:
        """LD r^2 used against the reference/top SNP during LD filtering."""
        r = self.dosage_ld.r(snp, top_snp)
        if self.kind == "bfile":
            return r * r
        raw = f32(r) if self.indicator == 0 else f32(r * r)
        # C++ convention: fetch_ld_by_id returns float32 raw float; caller squares
        # it only when indicator == 0 (smr_heidi.cpp:2111-2112 and 2205-2206).
        return raw * raw if self.indicator == 0 else raw


# ---------------------------------------------------------------------------
# SMR statistics and top-SNP selection
# ---------------------------------------------------------------------------

def max_abs_id(z_values: Sequence[float]) -> int:
    """Port of CommFunc::max_abs_id.

    # C++ convention: ties within 1e-6 (cmp_val - tmp_val < 1e-6) replace cmp_val
    # with tmp_val (even if slightly smaller) and choose the LATER index.
    """
    idx = 0
    cmp_val = abs(z_values[0])
    for i in range(1, len(z_values)):
        tmp_val = abs(z_values[i])
        if cmp_val - tmp_val < 1.0e-6:
            cmp_val = tmp_val
            idx = i
    return idx


@dataclass(frozen=True)
class SnpRecord:
    snp_id: str
    chrom: int
    bp: int
    a1: str
    a2: str
    bx: float  # b_eQTL (already float32-rounded as stored in BESD)
    se_x: float  # se_eQTL (float32-rounded)
    by: float  # b_GWAS (float64)
    se_y: float  # se_GWAS (float64)
    freq: float  # reference-panel A1 frequency = mean dosage / 2

    @property
    def zx(self) -> float:
        return self.bx / self.se_x

    @property
    def zy(self) -> float:
        return self.by / self.se_y


def literal_zsmr_top_index(cands: Sequence[SnpRecord], p_smr: float) -> int:
    """Literal max |b_SMR / se_SMR| among cis SNPs with p_eQTL <= p_smr (pure formula).

    Returns -1 when no candidate passes p_smr. Provided for comparison with SMR's
    C++ --opt-selection implementation (`max_zsmr_opt_index`); on the seed-42
    fixture both select rs1005 for PROBE2, but their ranking formulas differ.
    """
    best_id = -1
    best_abs_z = -1.0
    for i, rec in enumerate(cands):
        pxz = chisq_sf(rec.zx * rec.zx, 1.0)
        if pxz <= p_smr:
            b_smr, se_smr, _ = smr_wald(rec.by, rec.se_y, rec.bx, rec.se_x)
            abs_z = abs(b_smr / se_smr)
            if abs_z > best_abs_z:
                best_abs_z = abs_z
                best_id = i
    return best_id


def smr_wald(by: float, se_y: float, bx: float, se_x: float) -> Tuple[float, float, float]:
    """b_SMR = b_y/b_x, first-order delta SE (independent samples), chi2(1) p."""
    b_smr = by / bx
    se_smr = math.sqrt((se_y * se_y * bx * bx + se_x * se_x * by * by) / (bx ** 4))
    z_smr = b_smr / se_smr
    p_smr = chisq_sf(z_smr * z_smr, 1.0)
    return b_smr, se_smr, p_smr


def max_zsmr_opt_index(cands: Sequence[SnpRecord], p_smr: float) -> int:
    """--opt-selection index (SMR's max_zsmr_id).

    # C++ convention: SMR's --opt-selection does NOT literally maximize
    # |b_SMR/se_SMR| or |z_eQTL|; max_zsmr_id (smr_heidi.cpp:2404) maximizes
    # zxy2 = (zx^2 * zy^2) / (zx^2 + zy^2) (the approximate SMR chi-square statistic
    # for SNP-based heritability z_zy under linkage, distinct from Wald z_SMR) over
    # cis SNPs with p_eQTL <= p_smr, using strict '>' so the FIRST max wins ties.
    """
    best_id = -1
    best_zxy2 = -9.0
    for i, rec in enumerate(cands):
        zxz = rec.bx / rec.se_x
        pxz = chisq_sf(zxz * zxz, 1.0)
        if pxz <= p_smr:
            zyz = rec.by / rec.se_y
            zxy2 = (zxz * zxz * zyz * zyz) / (zxz * zxz + zyz * zyz)
            if zxy2 > best_zxy2:
                best_zxy2 = zxy2
                best_id = i
    return best_id


# ---------------------------------------------------------------------------
# HEIDI: published standard formulas vs SMR's C++ pipeline
# ---------------------------------------------------------------------------

def heidi_residual_test(
    by: Sequence[float],
    bx: Sequence[float],
    se_y: Sequence[float],
    se_x: Sequence[float],
    ld_r: Sequence[Sequence[float]],
    b_smr: float,
) -> Tuple[float, float, int]:
    """Published residual formulation: d_i = b_GWAS,i - b_SMR * b_eQTL,i.

    Under H0 of a common SMR ratio and non-overlapping GWAS/eQTL samples,
    Cov(b_GWAS,i, b_GWAS,j) = r_ij se_y,i se_y,j and
    Cov(b_eQTL,i, b_eQTL,j) = r_ij se_x,i se_x,j (LD-induced covariance of marginal
    estimates), with cross-covariances 0. Then
        V_ij = r_ij (se_y,i se_y,j + b_SMR^2 se_x,i se_x,j)
    and T = d' V^-1 d is compared to chi-square(df = m - 1) (df reduced by 1 for the
    estimated common ratio b_SMR).
    Returns (T, p_chisq, df).
    """
    m = len(by)
    d = [by[i] - b_smr * bx[i] for i in range(m)]
    v = [
        [ld_r[i][j] * (se_y[i] * se_y[j] + b_smr * b_smr * se_x[i] * se_x[j]) for j in range(m)]
        for i in range(m)
    ]
    v_inv = invert_spd(v)
    # Quadratic form d' V^-1 d.
    vd = mat_vec(v_inv, d)
    t_stat = dot(d, vd)
    df = m - 1
    return t_stat, chisq_sf(t_stat, df), df


def ratio_delta_covariance(
    by: Sequence[float],
    bx: Sequence[float],
    se_y: Sequence[float],
    se_x: Sequence[float],
    ld_r: Sequence[Sequence[float]],
) -> Matrix:
    """First-order delta-method covariance of per-SNP ratios b_y,i / b_x,i.

    With independent GWAS and eQTL samples, gradient g_i = (1/b_xi, -b_yi/b_xi^2)
    gives Var(ratio_i) = se_yi^2/b_xi^2 + by_i^2 se_xi^2/b_xi^4 and
    Cov(ratio_i, ratio_j) = r_ij (se_yi se_yj/(b_xi b_xj) + ratio_i ratio_j se_xi se_xj/(b_xi b_xj))
    = r_ij (se_yi se_yj + b_yi b_yj/(b_xi b_xj) se_xi se_xj) / (b_xi b_xj). Written via
    z_xi = b_xi/se_xi so the second term is ratio_i*ratio_j/(z_xi*z_xj).
    """
    m = len(by)
    ratio = [by[i] / bx[i] for i in range(m)]
    z_x = [bx[i] / se_x[i] for i in range(m)]
    out: Matrix = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            term = (se_y[i] * se_y[j]) / (bx[i] * bx[j]) + (ratio[i] * ratio[j]) / (z_x[i] * z_x[j])
            out[i][j] = ld_r[i][j] * term
    return out


def heidi_ratio_quadratic_test(
    by: Sequence[float],
    bx: Sequence[float],
    se_y: Sequence[float],
    se_x: Sequence[float],
    ld_r: Sequence[Sequence[float]],
    ref_index: Optional[int] = None,
) -> Tuple[float, float, int]:
    """Standard heterogeneity quadratic test on per-SNP ratio estimates.

    Uses clean delta-method covariance C (no extra terms) and contrasts
    dev_i = ratio_i - ratio_ref for i != ref (ref defaults to max |z_eQTL| among
    retained SNPs), covariance V_dev, T = dev' V_dev^-1 dev ~ chi2(m-1).
    Returns (T, p_chisq, df).
    """
    n = len(by)
    z_x = [bx[i] / se_x[i] for i in range(n)]
    if ref_index is None:
        ref_index = max(range(n), key=lambda i: abs(z_x[i]))
    cov_r = ratio_delta_covariance(by, bx, se_y, se_x, ld_r)
    others = [i for i in range(n) if i != ref_index]
    dev = [by[i] / bx[i] - by[ref_index] / bx[ref_index] for i in others]
    v_dev = [
        [cov_r[i][j] - cov_r[i][ref_index] - cov_r[ref_index][j] + cov_r[ref_index][ref_index] for j in others]
        for i in others
    ]
    v_inv = invert(v_dev)
    t_stat = dot(dev, mat_vec(v_inv, dev))
    df = n - 1
    return t_stat, chisq_sf(t_stat, df), df


def heidi_cpp_core(
    by: Sequence[float],
    bx: Sequence[float],
    se_y: Sequence[float],
    se_x: Sequence[float],
    ld_c: Sequence[Sequence[float]],
    normal_sf: Callable[[float], float] = norm_sf_cpp,
) -> Tuple[float, int]:
    """SMR's bxy_hetero3 + est_cov_bxy + pchisqsum (non-sample-overlap branch).

    Returns (p_HEIDI, internal_nsnp) where internal_nsnp is m-1 on success (SMR's
    .smr writer prints internal_nsnp + 1 = m) and (-9.0, -9) is returned by callers
    for skipped tests.
    """
    m = len(by)
    if m <= 1:
        return -9.0, -9
    bxy = [by[i] / bx[i] for i in range(m)]
    zsxz = [bx[i] / se_x[i] for i in range(m)]

    # C++ convention (smr_heidi.cpp:117): reference ratio is the SNP with maximum
    # |z_eQTL| among the retained HEIDI SNPs, NOT the SMR top SNP (which under
    # --opt-selection can differ) and NOT a joint estimate b_SMR.
    maxid = max_abs_id(zsxz)

    # C++ convention (smr_heidi.cpp:58-68, est_cov_bxy): covariance matrix of ratio
    # estimates contains an EXTRA subtraction term
    #     - bxy_i * bxy_j / (zsxz_i^2 * zsxz_j^2)
    # which is absent from the standard delta-method covariance (compare
    # ratio_delta_covariance above). It is also NOT multiplied by LD r_ij.
    covbxy: Matrix = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            ratio_part = bxy[i] * bxy[j]
            z_part = zsxz[i] * zsxz[j]
            covbxy[i][j] = (
                ld_c[i][j] * ((se_y[i] * se_y[j]) / (bx[i] * bx[j]) + ratio_part / z_part)
                - ratio_part / ((z_part * z_part))
            )

    # C++ convention (smr_heidi.cpp:119-120): deviation vector is difference of
    # ratios bxy_ref - bxy_j (signed), rather than residuals b_y - b_SMR * b_x.
    dev = [0.0] * (m - 1)
    for j in range(maxid):
        dev[j] = bxy[maxid] - bxy[j]
    for j in range(maxid + 1, m):
        dev[j - 1] = bxy[maxid] - bxy[j]

    tmp1 = covbxy[maxid][maxid]
    tmp3 = [covbxy[maxid][i] for i in range(maxid)] + [
        covbxy[maxid][i] for i in range(maxid + 1, m)
    ]
    others = [i for i in range(m) if i != maxid]
    vdev = [
        [
            tmp1 + covbxy[i][j] - tmp3[b] - tmp3[a]
            for b, j in enumerate(others)
        ]
        for a, i in enumerate(others)
    ]

    # C++ convention (smr_heidi.cpp:140-151): +1e-8 diagonal ridge ("in R code") and
    # test statistic = SUM of marginal squared standardized deviations
    # sum_j dev_j^2 / var_j (ignoring off-diagonal terms in the quadratic form)
    # rather than the published quadratic form d' V_d^{-1} d.
    for i in range(m - 1):
        vdev[i][i] += 1.0e-8
    sum_chisq_dev = 0.0
    for i, orig_i in enumerate(others):
        var_dev_i = tmp1 + covbxy[orig_i][orig_i] - 2.0 * tmp3[i] + 1.0e-8
        sum_chisq_dev += (dev[i] * dev[i]) / var_dev_i

    # C++ convention (smr_heidi.cpp:153-161): p-value is evaluated as a weighted
    # chi-square sum with weights = eigenvalues of corr(V_d) via Kuonen saddlepoint
    # pchisqsum (with C++ A&S normal approximation), not chi-square(m-1) survival.
    corr_dev = [
        [vdev[a][b] / math.sqrt(vdev[a][a] * vdev[b][b]) for b in range(m - 1)]
        for a in range(m - 1)
    ]
    lam = symmetric_eigenvalues(corr_dev)
    pdev = pchisqsum_cpp(sum_chisq_dev, lam, normal_sf)
    return pdev, m - 1


@dataclass(frozen=True)
class HeidiSettings:
    p_heidi: float = DEFAULT_P_HEIDI
    ld_lower: float = DEFAULT_LD_LOWER
    ld_upper: float = DEFAULT_LD_UPPER
    min_m: int = DEFAULT_M_MIN
    max_m: int = DEFAULT_M_MAX
    heidi_mtd: int = 1
    heidi_off: bool = False


def rm_cor_sbat_indices(r_mat: Sequence[Sequence[float]], r_cutoff: float) -> List[int]:
    """SMR's rm_cor_sbat pairwise pruning (approximate maximum independent set).

    # C++ convention (smr_heidi.cpp:1032-1070): collects ALL pairs with
    # |r_ij| > r_cutoff, computes static degrees on that edge list, then for EVERY
    # original edge marks a (when degree[a] >= degree[b]) or b for removal using the
    # ORIGINAL degrees (not updated after removals). Ties in degree remove the
    # smaller position index a.
    """
    m = len(r_mat)
    edges = []
    for i in range(1, m):
        for j in range(i):
            if abs(r_mat[i][j]) > r_cutoff:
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


def _update_snidx_topk(z_sub_all: Sequence[float], sn_ids: List[int], max_snp_slct: int) -> List[int]:
    """Port of update_snidx: when len > max_snp_slct keep top-K |z| sorted by -|z|.

    # C++ convention: uses std::nth_element + std::sort on |zxz| descending with
    # strict '>' comparator (first tie-break order unspecified in C++ but fixed for
    # a given binary/stdlib). Fixture z values used here have strict top-K margins.
    """
    if len(sn_ids) > max_snp_slct:
        ordered = sorted(sn_ids, key=lambda idx: -abs(z_sub_all[idx]))
        return ordered[:max_snp_slct]
    return list(sn_ids)


@dataclass(frozen=True)
class HeidiOutcome:
    p_heidi: Optional[float]  # None -> NA in .smr
    nsnp: Optional[int]  # reported nsnp_HEIDI (= retained count m; None -> NA)
    records: List[SnpRecord]  # final retained SNP records in test order
    smrwk_indices: List[int]  # positions of `records` in smrwk


def select_heidi_and_test(
    smrwk: Sequence[SnpRecord],
    smr_maxid: int,
    settings: HeidiSettings,
    ld_source: LDSource,
    is_target_mode: bool,
) -> HeidiOutcome:
    """Full HEIDI SNP filtering + SMR's C++ HEIDI statistic on `smrwk`.

    Branch selection pinned from smr_heidi.cpp call sites:
      * --bfile without --target-snp and heidi_mtd=1 -> heidi_test_new (line 1566).
      * --bfile and heidi_mtd=0 -> heidi_test legacy (line 1568; even with target).
      * --bfile with --target-snp -> heidi_test_ref_new with refid=maxid (line 1563).
      * --bld (ldInfo overload) ALWAYS -> heidi_test_ref_new with refid=maxid
        (line 1796, regardless of heidi_mtd or whether --target-snp was passed).
        This is a non-obvious C++ dispatch rule: on --bld runs even non-target
        probes use their SMR top SNP as HEIDI reference SNP in heidi_test_ref_new.
    """
    if settings.heidi_off:
        return HeidiOutcome(None, None, [], [])

    # C++ convention: threshold on z_eQTL^2 with > 1e-6 slack. Threshold value uses
    # SMR's chi_val (not exact chisq_ppf) because chi_val's `1 - gammp` cancellation
    # saturates for p_heidi < ~1e-16 (see chi_val_cpp docstring).
    thresh_heidi = chi_val_cpp(settings.p_heidi, 1.0)
    z_all = [rec.zx for rec in smrwk]

    is_bld = ld_source.kind != "bfile"
    # C++ branch (smr_heidi.cpp:1561-1568): on --bfile, new_heidi_mth is checked
    # BEFORE refSNP, so heidi_mtd=0 selects legacy heidi_test even with target SNP.
    # On --bld the ldInfo overload only calls heidi_test_ref_new.
    use_legacy = (not is_bld) and settings.heidi_mtd == 0
    ref_branch = is_bld or (is_target_mode and not use_legacy)

    if use_legacy:
        # Legacy heidi_test: uses SMR's top maxid and only r^2 upper pruning
        # against maxid (NO ld_min lower bound, NO pairwise pruning, NO max_m cap).
        top_id = smrwk[smr_maxid].snp_id
        ld_r2 = [ld_source.dosage_ld.r(rec.snp_id, top_id) ** 2 for rec in smrwk]
        sn_ids: List[int] = []
        for i in range(len(smrwk)):
            z_ok = (z_all[i] * z_all[i] - thresh_heidi) > 1.0e-6
            if abs(settings.ld_upper - 1.0) < 1.0e-6:
                if z_ok:
                    sn_ids.append(i)
            elif i != smr_maxid:
                # C++ convention (get_square_ldpruning_idxes): (r^2 - ld_top) < 1e-6.
                if z_ok and (ld_r2[i] - settings.ld_upper) < 1.0e-6:
                    sn_ids.append(i)
            elif z_ok:
                sn_ids.append(i)
        if len(sn_ids) < settings.min_m:
            return HeidiOutcome(None, None, [], [])
        recs = [smrwk[i] for i in sn_ids]
        ld_c = [[ld_source.r_for_cov(a.snp_id, b.snp_id) for b in recs] for a in recs]
        pdev, _ = heidi_cpp_core(
            [r.by for r in recs], [r.bx for r in recs],
            [r.se_y for r in recs], [r.se_x for r in recs], ld_c,
        )
        if pdev < 0.0:
            return HeidiOutcome(None, None, [], [])
        return HeidiOutcome(pdev, len(recs), recs, list(sn_ids))

    if ref_branch:
        refid = smr_maxid
        sn_ids = [
            i for i in range(len(smrwk))
            if i == refid or (z_all[i] * z_all[i] - thresh_heidi > 1.0e-6)
        ]
    else:
        sn_ids = [i for i in range(len(smrwk)) if z_all[i] * z_all[i] - thresh_heidi > 1.0e-6]
    if len(sn_ids) < settings.min_m:
        return HeidiOutcome(None, None, [], [])

    # MAX_NUM_LD (500) cap (no-op on small fixture, implemented for completeness).
    sn_ids = _update_snidx_topk(z_all, sn_ids, MAX_NUM_LD)
    ref_snp_id = smrwk[refid].snp_id if ref_branch else None
    if ref_branch and refid not in sn_ids:
        # C++ convention: re-appends original smrwk index refid.
        sn_ids.append(refid)

    smrwk_heidi = [smrwk[i] for i in sn_ids]

    if not ref_branch:
        # heidi_test_new (bInfo): max |z| inside HEIDI subset, strict bounds.
        maxid_heidi = max_abs_id([r.zx for r in smrwk_heidi])
        if abs(settings.ld_upper - 1.0) > 1.0e-6 or settings.ld_lower > 0.0:
            sn_ids_kept = []
            for i, rec in enumerate(smrwk_heidi):
                if i == maxid_heidi:
                    sn_ids_kept.append(i)
                else:
                    r2 = ld_source.r2_to_top_filter(rec.snp_id, smrwk_heidi[maxid_heidi].snp_id)
                    if (r2 < settings.ld_upper) and (r2 > settings.ld_lower):
                        sn_ids_kept.append(i)
        else:
            sn_ids_kept = list(range(len(smrwk_heidi)))
        if len(sn_ids_kept) < settings.min_m:
            return HeidiOutcome(None, None, [], [])
        smrwk_kept = [smrwk_heidi[i] for i in sn_ids_kept]
        orig_positions_in_smrwk = [sn_ids[i] for i in sn_ids_kept]
    else:
        # heidi_test_ref_new: LD filter against refrs (SNP ID match for ref position),
        # upper 1e-6 slack on r^2 in BOTH bfile and bld overloads.
        ref_pos_heidi = next(i for i, r in enumerate(smrwk_heidi) if r.snp_id == ref_snp_id)
        if abs(settings.ld_upper - 1.0) > 1.0e-6 or settings.ld_lower > 0.0:
            sn_ids_kept = []
            for i, rec in enumerate(smrwk_heidi):
                if i == ref_pos_heidi:
                    sn_ids_kept.append(i)
                else:
                    r2 = ld_source.r2_to_top_filter(rec.snp_id, ref_snp_id)
                    if (r2 - settings.ld_upper) < 1.0e-6 and r2 > settings.ld_lower:
                        sn_ids_kept.append(i)
        else:
            sn_ids_kept = list(range(len(smrwk_heidi)))
        if len(sn_ids_kept) < settings.min_m:
            return HeidiOutcome(None, None, [], [])
        smrwk_kept = [smrwk_heidi[i] for i in sn_ids_kept]
        orig_positions_in_smrwk = [sn_ids[i] for i in sn_ids_kept]

    # Pairwise pruning rm_cor_sbat on C of smrwk_kept, then max_m cap.
    c_full = [
        [ld_source.r_for_cov(a.snp_id, b.snp_id) for b in smrwk_kept]
        for a in smrwk_kept
    ]
    ld_top = math.sqrt(settings.ld_upper)
    rm_ids = rm_cor_sbat_indices(c_full, ld_top) if ld_top < 1.0 else []
    if len(smrwk_kept) - len(rm_ids) < settings.min_m:
        return HeidiOutcome(None, None, [], [])
    rm_set = set(rm_ids)
    sn_ids_final = [i for i in range(len(smrwk_kept)) if i not in rm_set]
    z_kept = [r.zx for r in smrwk_kept]
    sn_ids_final = _update_snidx_topk(z_kept, sn_ids_final, settings.max_m)
    if not sn_ids_final:
        return HeidiOutcome(None, None, [], [])

    final_records = [smrwk_kept[i] for i in sn_ids_final]
    c_sub = [[c_full[i][j] for j in sn_ids_final] for i in sn_ids_final]
    ref_absent_after_cap = False
    if ref_branch:
        ref_pos_kept = next(i for i, r in enumerate(smrwk_kept) if r.snp_id == ref_snp_id)
        if ref_pos_kept not in sn_ids_final:
            # C++ convention (heidi_test_ref_new lines 2048-2051): replaces last
            # element of sn_ids AFTER C was subsetted (leaves C aligned with the
            # pre-replacement last position). Flagged so we don't silently treat
            # final_records and c_sub as aligned.
            sn_ids_final[-1] = ref_pos_kept
            final_records[-1] = smrwk_kept[ref_pos_kept]
            ref_absent_after_cap = True

    pdev, _ = heidi_cpp_core(
        [r.by for r in final_records], [r.bx for r in final_records],
        [r.se_y for r in final_records], [r.se_x for r in final_records], c_sub,
    )
    if pdev < 0.0:
        return HeidiOutcome(None, None, [], [])
    if ref_absent_after_cap:
        # Map final records by SNP ID to original smrwk positions.
        id_to_pos = {r.snp_id: pos for pos, r in enumerate(smrwk)}
        orig_final = [id_to_pos[r.snp_id] for r in final_records]
    else:
        orig_final = [orig_positions_in_smrwk[i] for i in sn_ids_final]
    return HeidiOutcome(pdev, len(sn_ids_final), final_records, orig_final)


# ---------------------------------------------------------------------------
# Self-validation against hand-computed known answers
# ---------------------------------------------------------------------------

def _assert_close(actual: float, expected: float, tol: float, label: str) -> None:
    if not math.isclose(actual, expected, rel_tol=tol, abs_tol=tol):
        raise AssertionError(f"Self-validation {label}: got {actual:.17g}, expected {expected:.17g} (tol={tol})")


def self_validate() -> None:
    """Run known-answer tests on linear algebra, chi2 SF, LD, SMR and HEIDI."""
    # 1. Chi-square survival against exact closed forms / recurrences / known constants.
    # For df=1: Q(1/2, x/2) = erfc(sqrt(x/2)); recurrence in df by 2:
    # SF(x, df+2) = SF(x, df) + exp(-x/2)*(x/2)**(df/2)/Gamma(df/2+1).
    for df in (1, 3, 5, 7, 2, 4, 6, 8, 10):
        for x in (0.1, 1.0, 3.7, 12.5, 40.0):
            if df % 2 == 1:
                exact = math.erfc(math.sqrt(x / 2.0))
                k = 1
            else:
                exact = math.exp(-x / 2.0)
                k = 2
            kk = k
            while kk < df:
                exact += math.exp(-x / 2.0) * ((x / 2.0) ** (kk / 2.0)) / math.gamma(kk / 2.0 + 1.0)
                kk += 2
            _assert_close(chisq_sf(x, df), exact, 1.0e-13, f"chi2_sf({x},{df}) recurrence")
    # Published table constants (5% and 1% critical values).
    for df, crit_05, crit_01 in (
        (1, 3.8414588206941254, 6.634896601021216),
        (2, 5.991464547107983, 9.210340371976184),
        (5, 11.070497693516355, 15.086272469388991),
        (10, 18.307038053275143, 23.20925115895436),
    ):
        _assert_close(chisq_sf(crit_05, df), 0.05, 1.0e-12, f"chi2 table 5% df={df}")
        _assert_close(chisq_sf(crit_01, df), 0.01, 1.0e-12, f"chi2 table 1% df={df}")
        _assert_close(chisq_ppf(0.05, df), crit_05, 1.0e-10, f"chisq_ppf 0.05 df={df}")
    # C++ chi_val vs exact ppf: close in moderate regime, saturating in far tail.
    _assert_close(chi_val_cpp(0.05, 1.0), 3.8414588206941254, 1.0e-6, "chi_val_cpp(0.05)")
    if abs(chi_val_cpp(1.0e-40, 1.0) - chisq_ppf(1.0e-40, 1.0)) < 50.0:
        raise AssertionError("Expected C++ chi_val far-tail saturation vs exact chisq_ppf")
    # Non-integer df (1.75) cross-checked by independent Simpson integration of the
    # chi-square PDF from x to a far tail (plus negligible tail remainder).
    df_odd = 1.75
    x_odd = 3.2
    n_steps = 20000
    upper = 200.0
    h = (upper - x_odd) / n_steps

    def pdf(t: float) -> float:
        return math.exp((df_odd / 2.0 - 1.0) * math.log(t) - t / 2.0 - (df_odd / 2.0) * math.log(2.0) - math.lgamma(df_odd / 2.0))

    quad = pdf(x_odd) + pdf(upper)
    quad += 4.0 * sum(pdf(x_odd + (2 * j + 1) * h) for j in range(n_steps // 2))
    quad += 2.0 * sum(pdf(x_odd + 2 * j * h) for j in range(1, n_steps // 2))
    _assert_close(chisq_sf(x_odd, df_odd), quad * h / 3.0, 1.0e-10, "chi2_sf(1.75) Simpson quadrature")

    # 2. Linear algebra: hand-computed 3x3 SPD matrix Cholesky, solve, inverse.
    a3 = [[4.0, 2.0, 1.0], [2.0, 5.0, 2.0], [1.0, 2.0, 5.0]]
    # L by hand: L00=2, L10=1, L20=0.5; L11=sqrt(5-1)=2, L21=(2-0.5*1)/2=0.75;
    # L22 = sqrt(5 - 0.25 - 0.5625) = sqrt(4.1875) = sqrt(67)/4.
    l22 = math.sqrt(67.0) / 4.0
    l_expected = [[2.0, 0.0, 0.0], [1.0, 2.0, 0.0], [0.5, 0.75, l22]]
    l_got = cholesky(a3)
    prod_llt = mat_mul(l_got, transpose(l_got))
    for i in range(3):
        for j in range(3):
            _assert_close(prod_llt[i][j], a3[i][j], 1.0e-12, f"L*L^T[{i}][{j}]")
    for i in range(3):
        for j in range(3):
            _assert_close(l_got[i][j], l_expected[i][j], 1.0e-12, f"cholesky[{i}][{j}]")
    rhs = [3.0, 5.0, 7.0]
    sol = cholesky_solve(a3, rhs)
    for i in range(3):
        _assert_close(dot(a3[i], sol), rhs[i], 1.0e-12, f"cholesky_solve residual {i}")
    a_inv = invert(a3)
    # Verify inverse via A * A^-1 = I and Gaussian solve matches Cholesky solve.
    for i in range(3):
        _assert_close(solve_linear(a3, rhs)[i], sol[i], 1.0e-12, "gaussian vs cholesky solve")
    prod = mat_mul(a3, a_inv)
    for i in range(3):
        for j in range(3):
            _assert_close(prod[i][j], 1.0 if i == j else 0.0, 1.0e-12, "A*A^-1")
    eig2 = symmetric_eigenvalues([[2.0, 1.0], [1.0, 2.0]])
    _assert_close(eig2[0], 1.0, 1.0e-12, "eig2 small")
    _assert_close(eig2[1], 3.0, 1.0e-12, "eig2 large")

    # 3. LD hand-computed 2-SNP example with missing genotypes and mean imputation.
    # SNP A: [0, 1, 2, None] -> non-missing mean 1, centered [ -1, 0, 1, 0 ] (norm^2 = 2).
    # SNP B: [0, 2, 2, 1]    -> mean 5/4 = 1.25, centered [-1.25, 0.75, 0.75, -0.25].
    row_a = [0.0, 1.0, 2.0, None]
    row_b = [0.0, 2.0, 2.0, 1.0]
    # Hand dot of imputed centered vectors: (-1)(-1.25) + 0*(0.75) + 1*(0.75) + 0*(-0.25) = 2.0.
    # Norm A^2 = 2; Norm B^2 = 1.5625 + 0.5625 + 0.5625 + 0.0625 = 2.75.
    r_expected = 2.0 / math.sqrt(2.0 * 2.75)
    ld = DosageLD(["A", "B"], [row_a, row_b])
    _assert_close(ld.r("A", "B"), r_expected, 1.0e-14, "LD Pearson r hand value")
    _assert_close(ld.r("A", "B") ** 2, (r_expected ** 2), 1.0e-14, "LD r^2 hand value")
    _assert_close(dosage_frequency(row_a), 0.5, 1.0e-14, "freq hand value")

    # 4. Hand-computed SMR example at top SNP:
    # b_y = 1.2, se_y = 0.2, b_x = 0.8, se_x = 0.1 -> b_SMR = 1.5.
    # se_SMR^2 = (0.04*0.64 + 0.01*1.44)/(0.8^4) = (0.0256 + 0.0144)/0.4096 = 0.04/0.4096.
    b_s, se_s, p_s = smr_wald(1.2, 0.2, 0.8, 0.1)
    _assert_close(b_s, 1.5, 1.0e-14, "SMR b hand")
    _assert_close(se_s, math.sqrt(0.04 / 0.4096), 1.0e-14, "SMR se hand")
    _assert_close(p_s, math.erfc(abs(b_s / se_s) / math.sqrt(2.0)), 1.0e-14, "SMR p hand")

    # 5. Hand-computed 3-SNP HEIDI (published residual and ratio formulas).
    # 3 retained SNPs with known ratios, SEs and identity LD (independent SNPs):
    # b_y = [0.4, 0.6, 0.3], b_x = [0.8, 0.8, 0.8] -> ratios = [0.5, 0.75, 0.375].
    by3 = [0.4, 0.6, 0.3]
    bx3 = [0.8, 0.8, 0.8]
    sey3 = [0.2, 0.2, 0.2]
    sex3 = [0.1, 0.1, 0.1]
    eye3 = identity(3)
    # Residual test at b_smr = 0.5: d = by - 0.5*bx = [0.0, 0.2, -0.1].
    # V = diag(0.04 + 0.25*0.01) = diag(0.0425).
    t_res, p_res, df_res = heidi_residual_test(by3, bx3, sey3, sex3, eye3, 0.5)
    t_expected = (0.2 * 0.2 + 0.1 * 0.1) / 0.0425
    _assert_close(t_res, t_expected, 1.0e-12, "3-SNP HEIDI residual T hand")
    _assert_close(p_res, chisq_sf(t_expected, 2), 1.0e-12, "3-SNP HEIDI residual p hand")
    if df_res != 2:
        raise AssertionError("HEIDI residual df should be m-1 = 2")

    # Ratio quadratic test with identity LD, ref = SNP 0 (ratio 0.5). With identity
    # LD, C is diagonal (C11, C22 for SNPs 1 and 2; C00 for SNP 0) and ratios are
    # [0.5, 0.75, 0.375] so devs = [0.25, -0.125] and V_dev = [[a, b], [b, c]] with
    # a = C11 + C00, b = C00 (contrast covariance cross-term), c = C22 + C00.
    t_rat, p_rat, df_rat = heidi_ratio_quadratic_test(by3, bx3, sey3, sex3, eye3, ref_index=0)
    c00 = 0.04 / 0.64 + (0.5 * 0.5) / (8.0 * 8.0)
    c11 = 0.04 / 0.64 + (0.75 * 0.75) / (8.0 * 8.0)
    c22 = 0.04 / 0.64 + (0.375 * 0.375) / (8.0 * 8.0)
    a_d, b_d, c_d = c11 + c00, c00, c22 + c00
    x_d, y_d = 0.25, -0.125
    t_rat_exp = (c_d * x_d * x_d - 2.0 * b_d * x_d * y_d + a_d * y_d * y_d) / (a_d * c_d - b_d * b_d)
    _assert_close(t_rat, t_rat_exp, 1.0e-12, "3-SNP HEIDI ratio T hand")
    _assert_close(p_rat, chisq_sf(t_rat_exp, 2), 1.0e-12, "3-SNP HEIDI ratio p hand")
    if df_rat != 2:
        raise AssertionError("HEIDI ratio df should be m-1 = 2")

    # Extra linear algebra cross-checks: invert_spd vs general inverse, and Jacobi
    # eigenvalue sum/sum-of-squares invariants on a deterministic 10x10 matrix.
    spd_inv = invert_spd(a3)
    gen_inv = invert(a3)
    for i in range(3):
        for j in range(3):
            _assert_close(spd_inv[i][j], gen_inv[i][j], 1.0e-12, "invert_spd vs invert")
    rng_state = 123456789
    big: Matrix = [[0.0] * 10 for _ in range(10)]
    for i in range(10):
        for j in range(i, 10):
            rng_state = (1103515245 * rng_state + 12345) % (2 ** 31)
            val = rng_state / float(2 ** 31)
            big[i][j] = val
            big[j][i] = val
    eig_big = symmetric_eigenvalues(big)
    trace_big = sum(big[i][i] for i in range(10))
    frob2_big = sum(v * v for row in big for v in row)
    _assert_close(sum(eig_big), trace_big, 1.0e-11, "Jacobi trace invariant")
    _assert_close(dot(eig_big, eig_big), frob2_big, 1.0e-11, "Jacobi trace(A^2) invariant")

    # Saddlepoint self-check on equal weights: sum of 5 i.i.d. chi2(1) with equal
    # weights 1 is EXACTLY chi2(5), so pchisqsum's saddlepoint value at the exact
    # 5% critical value must approximate 0.05 closely (Kuonen accuracy ~0.05%).
    p_sad = pchisqsum_cpp(11.070497693516355, [1.0] * 5)
    _assert_close(p_sad, 0.05, 2.0e-3, "saddlepoint equal-weight chi2_5 check")


if __name__ == "__main__":
    self_validate()
    print("stat_oracle self-validation passed")
