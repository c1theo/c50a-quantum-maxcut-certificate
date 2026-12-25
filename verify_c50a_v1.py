#!/usr/bin/env python3
"""Verifier V1 (Decimal Fixed-Point D = 10**26, Machin pi, Adaptive Rational Bisection)
for C_50a (Quantum Max Cut approximation ratio lower bound).

Properties:
  - Pure Python 3 stdlib ONLY (ZERO floats, ZERO '/' ast.Div, ZERO assert, ZERO math/decimal/numpy).
  - Strict JSON loader rejecting any float literal or NaN/Infinity constant.
  - Verifies exact 8x8 Z[i] Pauli triangle positivity identity D^2 = 6D (D = D^*).
  - Verifies exact 4x4 Z[i] Bell-basis rank-1 marginal-preserving partial-singlet identities.
  - Verifies zero-Edmonds triangle-free Delta<=2 matching invariants for d2_unif.
  - Certifies C_50a >= claimed_lb over the entire closed interval s in [-1, 1/3] via gap-free
    left-to-right adaptive rational subdivision with Parseval-bounded Mehler-Hermite series.
"""

import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import sys


D_SCALE = 10 ** 26
D_COEFF = 10 ** 28


def reject_json_float(s):
    raise ValueError(f"Floating-point literal forbidden in exact rational JSON: {s!r}")


def reject_json_constant(s):
    raise ValueError(f"Non-finite JSON constant forbidden: {s!r}")


def load_strict_json(path):
    with open(path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=reject_json_float,
        parse_constant=reject_json_constant,
    )
    return data, digest


def frac_div(a, b):
    """Exact rational division without using the '/' AST operator."""
    if b == 0:
        raise ValueError("Division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def to_lo_i(fr, scale=D_SCALE):
    return (fr.numerator * scale) // fr.denominator


def to_hi_i(fr, scale=D_SCALE):
    return (fr.numerator * scale + fr.denominator - 1) // fr.denominator


def imul_lo(a_i, b_i, scale=D_SCALE):
    return (a_i * b_i) // scale


def imul_hi(a_i, b_i, scale=D_SCALE):
    return (a_i * b_i + scale - 1) // scale


def isqrt_exact(n):
    if n < 0:
        raise ValueError("isqrt of negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def verify_pauli_triangle_8x8(corrupt_sign=False):
    """Verify D = 3I + T_12 + T_13 + T_23 is Hermitian and obeys D^2 = 6D in exact 8x8 Z[i]."""
    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def kron(A, B):
        na, nb = len(A), len(B)
        out = [[(0, 0)] * (na * nb) for _ in range(na * nb)]
        for i in range(na):
            for j in range(na):
                for k in range(nb):
                    for l in range(nb):
                        out[i * nb + k][j * nb + l] = cmul(A[i][j], B[k][l])
        return out

    def kron3(A, B, C):
        return kron(kron(A, B), C)

    def m_add(A, B):
        n = len(A)
        return [[cadd(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]

    def m_mul(A, B):
        n = len(A)
        out = [[(0, 0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                s = (0, 0)
                for k in range(n):
                    s = cadd(s, cmul(A[i][k], B[k][j]))
                out[i][j] = s
        return out

    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]
    if corrupt_sign:
        Y2 = [[(0, 0), (0, 1)], [(0, 1), (0, 0)]]

    T12 = m_add(m_add(kron3(X2, X2, I2), kron3(Y2, Y2, I2)), kron3(Z2, Z2, I2))
    T13 = m_add(m_add(kron3(X2, I2, X2), kron3(Y2, I2, Y2)), kron3(Z2, I2, Z2))
    T23 = m_add(m_add(kron3(I2, X2, X2), kron3(I2, Y2, Y2)), kron3(I2, Z2, Z2))
    I8 = kron3(I2, I2, I2)
    I8_3 = [[(3 * I8[i][j][0], 3 * I8[i][j][1]) for j in range(8)] for i in range(8)]
    D = m_add(m_add(I8_3, T12), m_add(T13, T23))

    for i in range(8):
        for j in range(8):
            if D[i][j][0] != D[j][i][0] or D[i][j][1] != -D[j][i][1]:
                raise ValueError(f"8x8 Pauli D not Hermitian at ({i},{j})")

    D2 = m_mul(D, D)
    for i in range(8):
        for j in range(8):
            if D2[i][j] != (6 * D[i][j][0], 6 * D[i][j][1]):
                raise ValueError(f"8x8 Pauli D^2 != 6D at ({i},{j})")
    return True


def verify_bell_rank1_4x4(corrupt_bell=False):
    """Verify exact 4x4 Z[i] Bell-basis algebra for the rank-1 equal-norm partial-singlet state.

    Using the integer-scaled Bell matrix U = sqrt(2) * B with rows:
      0: |Psi-> = (0, 1, -1, 0)
      1: |Phi+> = (1, 0, 0, 1)
      2: |Phi-> = (1, 0, 0, -1)
      3: |Psi+> = (0, 1, 1, 0)
    so U * U^* = 2 * I_4. Then for any 4x4 operator M, M_bell_scaled = U * M * U^* = 2 * (B M B^*).
    We verify in exact 4x4 Z[i]:
      1. 2 * H_12 = I - X1 X2 - Y1 Y2 - Z1 Z2 transforms under U (...) U^* to diag(4, 0, 0, 0),
         i.e. H_12 = diag(2, 0, 0, 0) in Bell basis.
      2. U (Z1 + Z2) U^* has ONLY entries (1,2) = (2,1) = 4  =>  (Z1+Z2)_bell has (1,2)=(2,1)=2.
      3. U (X1 - X2) U^* has ONLY entries (0,2) = (2,0) = -4 =>  (X1-X2)_bell has (0,2)=(2,0)=-2.
      4. U (Z1 - Z2) U^* and U (X1 + X2) U^* have ZERO 3x3 top-left block (indices 0,1,2).
      5. U Y1 U^* and U Y2 U^* have purely imaginary entries on the 3x3 top-left block,
         so every real vector x|Psi-> + z|Phi+> + y|Phi-> has <Y1> = <Y2> = 0 identically!
    """
    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def kron2(A, B):
        out = [[(0, 0)] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for l in range(2):
                        out[2 * i + k][2 * j + l] = cmul(A[i][j], B[k][l])
        return out

    def m_mul(A, B):
        out = [[(0, 0)] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                s = (0, 0)
                for k in range(4):
                    s = cadd(s, cmul(A[i][k], B[k][j]))
                out[i][j] = s
        return out

    def m_add(A, B):
        return [[cadd(A[i][j], B[i][j]) for j in range(4)] for i in range(4)]

    def m_sub(A, B):
        return [[csub(A[i][j], B[i][j]) for j in range(4)] for i in range(4)]

    def m_dag(A):
        return [[(A[j][i][0], -A[j][i][1]) for j in range(4)] for i in range(4)]

    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]
    if corrupt_bell:
        X2 = [[(0, 0), (-1, 0)], [(1, 0), (0, 0)]]

    U = [
        [(0, 0), (1, 0), (-1, 0), (0, 0)],
        [(1, 0), (0, 0), (0, 0), (1, 0)],
        [(1, 0), (0, 0), (0, 0), (-1, 0)],
        [(0, 0), (1, 0), (1, 0), (0, 0)],
    ]
    Ud = m_dag(U)

    # Check U * U^dag = 2 * I4
    UUd = m_mul(U, Ud)
    for i in range(4):
        for j in range(4):
            exp = (2, 0) if i == j else (0, 0)
            if UUd[i][j] != exp:
                raise ValueError("Bell basis orthogonality failed")

    # 2*H = I - XX - YY - ZZ => U (2*H) Ud = 4 * diag(2,0,0,0) = diag(8,0,0,0)
    I4 = kron2(I2, I2)
    twoH = m_sub(m_sub(m_sub(I4, kron2(X2, X2)), kron2(Y2, Y2)), kron2(Z2, Z2))
    twoH_b = m_mul(m_mul(U, twoH), Ud)
    for i in range(4):
        for j in range(4):
            exp = (8, 0) if (i == 0 and j == 0) else (0, 0)
            if twoH_b[i][j] != exp:
                raise ValueError(f"4x4 Bell H_12 check failed at ({i},{j}): {twoH_b[i][j]}")

    # U (Z1 + Z2) Ud: only (1,2) and (2,1) equal (4,0)
    Zp_b = m_mul(m_mul(U, m_add(kron2(Z2, I2), kron2(I2, Z2))), Ud)
    for i in range(4):
        for j in range(4):
            exp = (4, 0) if ((i == 1 and j == 2) or (i == 2 and j == 1)) else (0, 0)
            if Zp_b[i][j] != exp:
                raise ValueError(f"4x4 Bell Z1+Z2 check failed at ({i},{j})")

    # U (X1 - X2) Ud: only (0,2) and (2,0) equal (-4,0)
    Xm_b = m_mul(m_mul(U, m_sub(kron2(X2, I2), kron2(I2, X2))), Ud)
    for i in range(4):
        for j in range(4):
            exp = (-4, 0) if ((i == 0 and j == 2) or (i == 2 and j == 0)) else (0, 0)
            if Xm_b[i][j] != exp:
                raise ValueError(f"4x4 Bell X1-X2 check failed at ({i},{j})")

    # U (Z1 - Z2) Ud and U (X1 + X2) Ud must vanish on top-left 3x3 block
    Zm_b = m_mul(m_mul(U, m_sub(kron2(Z2, I2), kron2(I2, Z2))), Ud)
    Xp_b = m_mul(m_mul(U, m_add(kron2(X2, I2), kron2(I2, X2))), Ud)
    for i in range(3):
        for j in range(3):
            if Zm_b[i][j] != (0, 0) or Xp_b[i][j] != (0, 0):
                raise ValueError(f"4x4 Bell orthogonal Pauli leak at ({i},{j})")

    # U Y1 Ud and U Y2 Ud must have zero real part on top-left 3x3 block
    Y1_b = m_mul(m_mul(U, kron2(Y2, I2)), Ud)
    Y2_b = m_mul(m_mul(U, kron2(I2, Y2)), Ud)
    for i in range(3):
        for j in range(3):
            if Y1_b[i][j][0] != 0 or Y2_b[i][j][0] != 0:
                raise ValueError(f"4x4 Bell Y real-part leak at ({i},{j})")
    return True


@lru_cache(None)
def factorial(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


@lru_cache(None)
def comb(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


@lru_cache(None)
def double_factorial(n):
    if n <= 0:
        return 1
    out = 1
    for k in range(n, 0, -2):
        out *= k
    return out


def trim_iv(iv, denom=D_COEFF):
    lo, hi = iv
    a = (lo.numerator * denom) // lo.denominator
    b = (hi.numerator * denom + hi.denominator - 1) // hi.denominator
    return Fraction(a, denom), Fraction(b, denom)


def iv_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def iv_scale(c, iv):
    if c >= 0:
        return c * iv[0], c * iv[1]
    return c * iv[1], c * iv[0]


def iv_sq(iv):
    lo, hi = iv
    if lo >= 0:
        return lo * lo, hi * hi
    if hi <= 0:
        return hi * hi, lo * lo
    m = -lo if -lo > hi else hi
    return Fraction(0), m * m


def iv_mul_pos(a, b):
    return a[0] * b[0], a[1] * b[1]


def atan_inv_bounds(m_int, terms=34):
    inv_m = Fraction(1, m_int)
    inv_m2 = inv_m * inv_m
    s = Fraction(0)
    p = inv_m
    lo = Fraction(0)
    hi = Fraction(1)
    for k in range(terms):
        term = p * Fraction(1, 2 * k + 1)
        if k % 2 == 0:
            s += term
            hi = s
        else:
            s -= term
            lo = s
        p *= inv_m2
    return lo, hi


@lru_cache(None)
def pi_bounds():
    a_lo, a_hi = atan_inv_bounds(5, terms=34)
    b_lo, b_hi = atan_inv_bounds(239, terms=14)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


@lru_cache(None)
def exp_neg_bounds(x, terms=24):
    """Exact alternating-series enclosure for exp(-x), 0 <= x <= 1, pure int directed rounding."""
    if x < 0 or x > 1:
        raise ValueError(f"exp_neg_bounds requires 0 <= x <= 1, got {x}")
    if x == 0:
        return Fraction(1), Fraction(1)
    x_lo_i = to_lo_i(x, D_SCALE)
    x_hi_i = to_hi_i(x, D_SCALE)
    if terms % 2 != 0:
        terms += 1
    t_hi_lo, t_hi_hi = D_SCALE, D_SCALE
    t_lo_lo, t_lo_hi = D_SCALE, D_SCALE
    s_lo = 0
    s_hi = 0
    for k in range(terms):
        if k % 2 == 0:
            s_lo += t_hi_lo
            s_hi += t_lo_hi
        else:
            s_lo -= t_hi_hi
            if k < terms - 1:
                s_hi -= t_lo_lo
        den_k = D_SCALE * (k + 1)
        t_hi_lo = (t_hi_lo * x_hi_i) // den_k
        t_hi_hi = (t_hi_hi * x_hi_i + den_k - 1) // den_k
        t_lo_lo = (t_lo_lo * x_lo_i) // den_k
        t_lo_hi = (t_lo_hi * x_lo_i + den_k - 1) // den_k
    return Fraction(s_lo, D_SCALE), Fraction(s_hi, D_SCALE)


def sqrt_bounds(y, prec_denom=D_SCALE):
    if y < 0:
        raise ValueError("sqrt of negative rational")
    if y == 0:
        return Fraction(0), Fraction(0)
    p = y.numerator
    q = y.denominator
    m_int = p * q * prec_denom * prec_denom
    r = isqrt_exact(m_int)
    denom = q * prec_denom
    return Fraction(r, denom), Fraction(r + 1, denom)


def hermite_he_coeffs(n):
    res = {}
    for k in range(n // 2 + 1):
        deg = n - 2 * k
        coeff = Fraction(((-1) ** k) * factorial(n), (1 << k) * factorial(k) * factorial(deg))
        res[deg] = coeff
    return res


def gen_laguerre_coeffs(p, alpha):
    return {
        j: Fraction(((-1) ** j) * comb(p + alpha, p - j), factorial(j))
        for j in range(p + 1)
    }


def radial_moment_coeff(d):
    if d % 2 == 0:
        return Fraction(double_factorial(d + 1)), False
    m = (d + 1) // 2
    return Fraction((1 << m) * factorial(m)), True


@lru_cache(None)
def wallis_integral(a, b):
    if a % 2 == 0 and b % 2 == 0:
        return Fraction(double_factorial(a - 1) * double_factorial(b - 1), 2 * double_factorial(a + b)), True
    if a % 2 == 1 and b % 2 == 1:
        p = (a - 1) // 2
        q = (b - 1) // 2
        return Fraction(factorial(p) * factorial(q), 2 * factorial(p + q + 1)), False
    return Fraction(double_factorial(a - 1) * double_factorial(b - 1), double_factorial(a + b)), False


@lru_cache(None)
def compute_mehler_hermite_exact(kappa_frac, k_max, r_wallis):
    pi_iv = pi_bounds()
    eta2 = Fraction(1) - kappa_frac * kappa_frac
    if not (0 <= eta2 < 1):
        raise ValueError(f"kappa must lie in (0, 1], got {kappa_frac}")

    w_bin = []
    eta_pow = Fraction(1)
    for r in range(r_wallis + 1):
        w_bin.append(Fraction(comb(2 * r, r), 1 << (2 * r)) * eta_pow)
        eta_pow *= eta2
    tail_factor = Fraction(0) if eta2 == 0 else frac_div(w_bin[r_wallis], Fraction(1) - eta2)
    r_count = 1 if eta2 == 0 else r_wallis

    ang_cache = {}

    def get_ang_iv(a, b):
        key = (a, b)
        if key in ang_cache:
            return ang_cache[key]
        rat_sum = Fraction(0)
        pi_sum = Fraction(0)
        for r in range(r_count):
            val, has_pi = wallis_integral(a, b + 2 * r)
            if has_pi:
                pi_sum += w_bin[r] * val
            else:
                rat_sum += w_bin[r] * val
        lo = rat_sum + pi_sum * pi_iv[0]
        hi = rat_sum + pi_sum * pi_iv[1]
        if tail_factor > 0:
            tval, thas_pi = wallis_integral(a, b + 2 * r_wallis)
            hi += tail_factor * tval * (pi_iv[1] if thas_pi else Fraction(1))
        res = trim_iv((lo, hi), denom=D_COEFF)
        ang_cache[key] = res
        return res

    h_polys = [hermite_he_coeffs(n) for n in range(k_max + 1)]
    l0_polys = [gen_laguerre_coeffs(p, 0) for p in range(k_max // 2 + 1)]
    l1_polys = [gen_laguerre_coeffs(p, 1) for p in range(k_max // 2 + 1)]

    def project_sq(p, m_mode, nz, sin_pow_f, cos_pow_f, coeff_f):
        l_poly = l0_polys[p] if m_mode == 0 else l1_polys[p]
        h_poly = h_polys[nz]
        k_deg = 2 * p + m_mode + nz
        k_odd = (k_deg % 2 == 1)
        total_iv = (Fraction(0), Fraction(0))
        for j, cj in l_poly.items():
            c_l = cj * Fraction(1, 1 << j)
            for dz, cz in h_poly.items():
                rad_c, _ = radial_moment_coeff(2 * j + m_mode + dz)
                ang_iv = get_ang_iv(2 * j + m_mode + sin_pow_f + 1, dz + cos_pow_f)
                total_iv = iv_add(total_iv, iv_scale(coeff_f * c_l * cz * rad_c, ang_iv))
        sq_iv = iv_sq(total_iv)
        norm_num = Fraction(1, factorial(nz))
        if m_mode == 1:
            norm_num *= Fraction(1, 2 * (p + 1))
        sq_iv = iv_scale(norm_num, sq_iv)
        if k_odd:
            sq_iv = iv_mul_pos(sq_iv, (frac_div(Fraction(2), pi_iv[1]), frac_div(Fraction(2), pi_iv[0])))
        return trim_iv(sq_iv, denom=D_SCALE)

    c0 = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    cth = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    for k in range(k_max + 1):
        for p in range(k // 2 + 1):
            nz = k - 2 * p
            if nz % 2 == 1:
                c0[k] = iv_add(c0[k], project_sq(p, 0, nz, 0, 1, kappa_frac))
            if nz % 2 == 0:
                cth[k] = iv_add(cth[k], project_sq(p, 0, nz, 1, 0, Fraction(-1)))
        if k >= 1:
            for p in range((k - 1) // 2 + 1):
                nz = k - 1 - 2 * p
                if nz % 2 == 0:
                    c0[k] = iv_add(c0[k], project_sq(p, 1, nz, 1, 0, Fraction(1)))
                if nz % 2 == 1:
                    cth[k] = iv_add(cth[k], project_sq(p, 1, nz, 0, 1, kappa_frac))

    cph = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    poch = Fraction(1)
    for m in range(k_max // 2 + 1):
        k = 2 * m + 1
        if k > k_max:
            break
        if m > 0:
            poch *= Fraction(2 * m - 1, 2)
        rat = (poch * poch) * Fraction(1, 4 * factorial(m) * factorial(m + 1))
        cph[k] = trim_iv((rat * pi_iv[0], rat * pi_iv[1]), denom=D_SCALE)
    return tuple(c0), tuple(cth), tuple(cph)


def parse_rat(pair, label):
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError(f"{label} must be [num, den]")
    if isinstance(pair[0], bool) or isinstance(pair[1], bool):
        raise ValueError(f"{label} entries cannot be bool")
    if not isinstance(pair[0], int) or not isinstance(pair[1], int):
        raise ValueError(f"{label} entries must be exact ints")
    num, den = pair[0], pair[1]
    if den <= 0:
        raise ValueError(f"{label} denominator must be positive")
    return Fraction(num, den)


def unif_cdf_exact(t, a, b):
    if t <= a:
        return Fraction(0)
    if t >= b:
        return Fraction(1)
    return frac_div(t - a, b - a)


def validate_pyth_triple(triple, label):
    if not isinstance(triple, list) or len(triple) != 3:
        raise ValueError(f"{label} must be [a, b, c]")
    for x in triple:
        if isinstance(x, bool) or not isinstance(x, int):
            raise ValueError(f"{label} entries must be exact ints")
    pa, pb, pc = triple[0], triple[1], triple[2]
    if pa <= 0 or pb <= 0 or pc <= 0 or pa * pa + pb * pb != pc * pc:
        raise ValueError(f"{label} invalid Pythagorean triple: {pa}^2 + {pb}^2 != {pc}^2")
    return pa, pb, pc


def verify_certificate(cert, corrupt_pauli=False, corrupt_bell=False):
    """Run complete exact zero-float verification of a C_50a certificate JSON."""
    verify_pauli_triangle_8x8(corrupt_sign=corrupt_pauli)
    verify_bell_rank1_4x4(corrupt_bell=corrupt_bell)

    if not isinstance(cert, dict):
        raise ValueError("Certificate root must be a JSON object")

    claimed_lb = parse_rat(cert["claimed_lb"], "claimed_lb")
    if not (Fraction(0) < claimed_lb < Fraction(1)):
        raise ValueError("claimed_lb out of (0, 1)")

    w_den = cert["weight_den"]
    k_max = cert["k_max"]
    r_wallis = cert["r_wallis"]
    for nm, val in (("weight_den", w_den), ("k_max", k_max), ("r_wallis", r_wallis)):
        if isinstance(val, bool) or not isinstance(val, int):
            raise ValueError(f"{nm} must be exact int")
    if w_den <= 0:
        raise ValueError("weight_den must be positive")
    if k_max < 12 or r_wallis < 24:
        raise ValueError("k_max / r_wallis too small")

    default_frame = cert.get("pythagorean_frame")
    if default_frame is not None:
        validate_pyth_triple(default_frame, "pythagorean_frame")

    comps = []
    w_sum = 0
    kappas_needed = set()
    breakpoints = {Fraction(-1), Fraction(-2, 3), Fraction(-1, 3), Fraction(0), Fraction(1, 3)}
    # Track exact boundary points s = -(1+2*tau)/3 where hyb_ps transitions from Case 1 (z>tau) to Case 2 (z<=tau)
    strict_left_jump_pts = {Fraction(-2, 3)}

    if not isinstance(cert.get("components"), list) or len(cert["components"]) == 0:
        raise ValueError("components must be a non-empty list")

    for idx, raw_c in enumerate(cert["components"]):
        if not isinstance(raw_c, dict) or "kind" not in raw_c:
            raise ValueError(f"component {idx}: malformed object")
        kind = raw_c["kind"]
        wn = raw_c["weight_num"]
        if isinstance(wn, bool) or not isinstance(wn, int) or wn <= 0:
            raise ValueError(f"component {idx}: weight_num must be positive int")
        w_sum += wn
        w = Fraction(wn, w_den)
        w_lo_i = to_lo_i(w)

        if kind == "auto_singlet":
            comps.append({"kind": "auto_singlet", "w": w, "w_lo_i": w_lo_i})
        elif kind == "d2_unif":
            ta = parse_rat(raw_c["tau_a"], f"component {idx} tau_a")
            tb = parse_rat(raw_c["tau_b"], f"component {idx} tau_b")
            # Require 1/3 <= tau_a < tau_b <= 1/2 so Delta(G_tau) <= 2 and triangle-free for all tau > tau_a
            if not (Fraction(1, 3) <= ta < tb <= Fraction(1, 2)):
                raise ValueError(f"component {idx}: invalid d2_unif [{ta}, {tb}] (need 1/3 <= tau_a < tau_b <= 1/2)")
            # Explicitly verify triangle exclusion at boundary tau_a >= 1/3: 3*(-(1+2*ta)/3) = -1 - 2*ta <= -5/3 < -1
            if -Fraction(1) - 2 * ta >= Fraction(-1):
                raise ValueError(f"component {idx}: triangle exclusion failed")
            comps.append({"kind": "d2_unif", "tau_a": ta, "tau_b": tb, "w": w, "w_lo_i": w_lo_i})
            for t in (ta, tb, Fraction(1) - ta, Fraction(1) - tb):
                s_pt = -(Fraction(1) + 2 * t) * Fraction(1, 3)
                if Fraction(-1) <= s_pt <= Fraction(1, 3):
                    breakpoints.add(s_pt)
        elif kind in ("exp_unif", "hyb_ps"):
            kappa = parse_rat(raw_c["kappa"], f"component {idx} kappa")
            if not (Fraction(0) < kappa <= Fraction(1)):
                raise ValueError(f"component {idx}: kappa out of (0, 1]")
            kappas_needed.add(kappa)
            fr = raw_c.get("frame", default_frame)
            pa, pb, pc = validate_pyth_triple(fr, f"component {idx} frame")
            sin2phi = Fraction(2 * pa * pb, pc * pc)
            sin2_p = Fraction(pa * pa, pc * pc)
            cos2_p = Fraction(pb * pb, pc * pc)
            lam = parse_rat(raw_c["lam"], f"component {idx} lam")
            a = parse_rat(raw_c["a"], f"component {idx} a")
            b = parse_rat(raw_c["b"], f"component {idx} b")
            if not (Fraction(0) < lam <= Fraction(1, 2)):
                raise ValueError(f"component {idx}: lam out of (0, 1/2]")
            if not (Fraction(0) < a < b <= Fraction(1, 2)):
                raise ValueError(f"component {idx}: invalid bin [{a}, {b}] (need 0 < a < b <= 1/2)")
            entry = {
                "kind": kind, "kappa": kappa, "lam": lam, "a": a, "b": b,
                "w": w, "w_lo_i": w_lo_i,
                "s2p_lo_i": to_lo_i(sin2phi),
                "sp2_hi_i": to_hi_i(sin2_p), "sp2_lo_i": to_lo_i(sin2_p),
                "cp2_lo_i": to_lo_i(cos2_p), "cp2_hi_i": to_hi_i(cos2_p),
            }
            for t in (a, b):
                for s_pt in (
                    -(Fraction(1) + 2 * t) * Fraction(1, 3),
                    -(Fraction(1) + 2 * (Fraction(1) - t)) * Fraction(1, 3),
                    (4 * t - Fraction(1)) * Fraction(1, 3),
                ):
                    if Fraction(-1) <= s_pt <= Fraction(1, 3):
                        breakpoints.add(s_pt)
            if kind == "hyb_ps":
                tau = parse_rat(raw_c["tau"], f"component {idx} tau")
                if not (Fraction(1, 2) <= tau < Fraction(1)):
                    raise ValueError(f"component {idx}: hyb_ps tau={tau} out of [1/2, 1)")
                cn, sn, cd = validate_pyth_triple(raw_c["bloch_triple"], f"component {idx} bloch_triple")
                c_fr = Fraction(cn, cd)
                sc_fr = Fraction(sn, cd)
                entry["tau"] = tau
                entry["s_tau"] = -(Fraction(1) + 2 * tau) * Fraction(1, 3)
                entry["s_1mtau"] = -(Fraction(1) + 2 * (Fraction(1) - tau)) * Fraction(1, 3)
                entry["c_lo_i"] = to_lo_i(c_fr)
                entry["c2_lo_i"] = to_lo_i(c_fr * c_fr)
                entry["one_plus_sc_lo_i"] = to_lo_i(Fraction(1) + sc_fr)
                breakpoints.add(entry["s_tau"])
                breakpoints.add(entry["s_1mtau"])
                strict_left_jump_pts.add(entry["s_tau"])
            comps.append(entry)
        else:
            raise ValueError(f"component {idx}: unknown kind {kind!r}")

    if w_sum != w_den:
        raise ValueError(f"Weight sum mismatch: {w_sum} != {w_den}")

    mh_map = {kp: compute_mehler_hermite_exact(kp, k_max, r_wallis) for kp in sorted(kappas_needed)}
    mh_int = {}
    for kp, (c0, cth, cph) in mh_map.items():
        mh_int[kp] = (
            [(to_lo_i(lo), to_hi_i(hi)) for lo, hi in c0],
            [(to_lo_i(lo), to_hi_i(hi)) for lo, hi in cth],
            [(to_lo_i(lo), to_hi_i(hi)) for lo, hi in cph],
        )

    def eval_series_int(coeffs_i, x_lo, x_hi, is_even):
        x_lo_i = to_lo_i(x_lo)
        x_hi_i = to_hi_i(x_hi)
        sum_lo_c_i = 0
        f_lo_i = 0
        f_hi_i = 0
        start = 0 if is_even else 1
        p_lo_i = D_SCALE if is_even else x_lo_i
        p_hi_i = D_SCALE if is_even else x_hi_i
        x_lo2_i = (x_lo_i * x_lo_i) // D_SCALE
        x_hi2_i = (x_hi_i * x_hi_i + D_SCALE - 1) // D_SCALE
        for k in range(start, k_max + 1, 2):
            c_lo_i, c_hi_i = coeffs_i[k]
            sum_lo_c_i += c_lo_i
            f_lo_i += (c_lo_i * p_lo_i) // D_SCALE
            f_hi_i += (c_hi_i * p_hi_i + D_SCALE - 1) // D_SCALE
            p_lo_i = (p_lo_i * x_lo2_i) // D_SCALE
            p_hi_i = (p_hi_i * x_hi2_i + D_SCALE - 1) // D_SCALE
        rem_c_i = D_SCALE - sum_lo_c_i
        if rem_c_i > 0:
            f_hi_i += (rem_c_i * p_hi_i + D_SCALE - 1) // D_SCALE
        return f_lo_i, f_hi_i

    exp1lam_lo_i = {}
    exp2lam_lo_i = {}
    for c in comps:
        if c["kind"] in ("exp_unif", "hyb_ps") and c["lam"] not in exp2lam_lo_i:
            e1_lo, _ = exp_neg_bounds(c["lam"])
            e2_lo, _ = exp_neg_bounds(2 * c["lam"])
            exp1lam_lo_i[c["lam"]] = to_lo_i(e1_lo)
            exp2lam_lo_i[c["lam"]] = to_lo_i(e2_lo)

    claimed_hi_i = to_hi_i(claimed_lb)

    def eval_comm_r1_i(c, f0_lo, fsum_lo, z_lo, one_minus_z_hi, exp_cache):
        lam = c["lam"]
        if lam not in exp_cache:
            e1_lo, _ = exp_neg_bounds(lam * one_minus_z_hi)
            e1_i = to_lo_i(e1_lo)
            e2_i = imul_lo(e1_i, e1_i)
            _, e2z_hi = exp_neg_bounds(2 * lam * z_lo)
            rad = Fraction(1) - e2z_hi
            sin_i = 0 if rad <= 0 else to_lo_i(sqrt_bounds(rad)[0])
            exp_cache[lam] = (e1_i, e2_i, sin_i)
        e1_i, e2_i, sin_i = exp_cache[lam]
        a, b = c["a"], c["b"]
        p_act = unif_cdf_exact(z_lo, a, b)
        p_lt_1mz = unif_cdf_exact(one_minus_z_hi, a, b)
        p_free = Fraction(1) - p_lt_1mz
        p_both = p_act - p_lt_1mz if p_act > p_lt_1mz else Fraction(0)
        p_act_only = p_act - p_both
        pf_i = to_lo_i(p_free)
        pb_i = to_lo_i(p_both)
        po_i = to_lo_i(p_act_only)
        e_c2_i = e2_i + imul_lo(pf_i, D_SCALE - e2_i)
        e_act_c_i = pb_i + imul_lo(po_i, e1_i)
        yx_i = imul_lo(imul_lo(imul_lo(e_act_c_i, sin_i), c["s2p_lo_i"]), fsum_lo)
        e_comm_i = (D_SCALE + imul_lo(e_c2_i, f0_lo) + yx_i) // 2
        return e_comm_i, e1_i, pf_i

    def eval_r1_subinterval_lb(s_lo, s_hi, point_mode=False):
        """Exact lower bound on sum_m w_m E_m(s) - claimed_lb*(1-3s)/2 for s in [s_lo, s_hi] <= [-1, -1/3].

        If point_mode is False, [s_lo, s_hi] is guaranteed not to straddle any strict jump breakpoint:
          - If s_hi <= s_tau: we certify the half-open interval [s_lo, s_hi) where z > tau strictly
            (the right endpoint s = s_tau itself is certified separately with point_mode=True!).
          - If point_mode is True (s_lo == s_hi): strict '>' comparisons apply at that exact point!
        """
        x_lo = -s_hi
        z_lo = (-Fraction(1) - 3 * s_hi) * Fraction(1, 2)
        one_minus_z_hi = Fraction(1) - z_lo

        f_vals = {}
        for kp, (c0_i, cth_i, cph_i) in mh_int.items():
            f0_lo, _ = eval_series_int(c0_i, x_lo, x_lo, is_even=False)
            fth_lo, _ = eval_series_int(cth_i, x_lo, x_lo, is_even=True)
            fph_lo, _ = eval_series_int(cph_i, x_lo, x_lo, is_even=False)
            f_vals[kp] = (f0_lo, fth_lo + fph_lo)

        exp_cache = {}
        eng_lo_i = 0
        for c in comps:
            kind = c["kind"]
            if kind == "auto_singlet":
                active = (z_lo > Fraction(1, 2)) if point_mode else (s_hi <= Fraction(-2, 3))
                e_m_i = 2 * D_SCALE if active else D_SCALE // 2
                eng_lo_i += imul_lo(c["w_lo_i"], e_m_i)
            elif kind == "d2_unif":
                # Monotone increasing in z => lower bound at z_lo!
                # E_d2(z) = 1/2 + (3/5)*F(z) + (9/10)*(1 - F(1 - z))
                fz = unif_cdf_exact(z_lo, c["tau_a"], c["tau_b"])
                f1mz = unif_cdf_exact(one_minus_z_hi, c["tau_a"], c["tau_b"])
                e_fr = Fraction(1, 2) + Fraction(3, 5) * fz + Fraction(9, 10) * (Fraction(1) - f1mz)
                eng_lo_i += imul_lo(c["w_lo_i"], to_lo_i(e_fr))
            elif kind == "exp_unif":
                f0_lo, fsum_lo = f_vals[c["kappa"]]
                e_comm_i, _, _ = eval_comm_r1_i(c, f0_lo, fsum_lo, z_lo, one_minus_z_hi, exp_cache)
                eng_lo_i += imul_lo(c["w_lo_i"], e_comm_i)
            elif kind == "hyb_ps":
                f0_lo, fsum_lo = f_vals[c["kappa"]]
                in_m = (z_lo > c["tau"]) if point_mode else (s_hi <= c["s_tau"])
                if in_m:
                    # Case 1: e in M_tau => E_in = (1 + f0)/2 * (1 + s_c)
                    e_m_i = imul_lo((D_SCALE + f0_lo) // 2, c["one_plus_sc_lo_i"])
                else:
                    e_comm_i, e1_i, pf_i = eval_comm_r1_i(c, f0_lo, fsum_lo, z_lo, one_minus_z_hi, exp_cache)
                    both_v0 = (one_minus_z_hi <= c["tau"])
                    if both_v0:
                        # Case 2: 1 - z <= tau => both endpoints deterministically in V_0
                        e_m_i = e_comm_i
                    else:
                        # Case 3: min(E_comm, E_3b, E_3c)
                        ec1_i = e1_i + imul_lo(pf_i, D_SCALE - e1_i)
                        e_3b_i = (D_SCALE + imul_lo(imul_lo(c["c_lo_i"], ec1_i), f0_lo)) // 2
                        e_3c_i = (D_SCALE + imul_lo(c["c2_lo_i"], f0_lo)) // 2
                        e_m_i = e_comm_i
                        if e_3b_i < e_m_i:
                            e_m_i = e_3b_i
                        if e_3c_i < e_m_i:
                            e_m_i = e_3c_i
                eng_lo_i += imul_lo(c["w_lo_i"], e_m_i)

        sdp_hi_i = to_hi_i((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return Fraction(eng_lo_i - imul_hi(claimed_hi_i, sdp_hi_i), D_SCALE)

    def eval_r2_subinterval_lb(s_lo, s_hi):
        """Exact lower bound on [-1/3, 0]."""
        x_lo = -s_hi
        x_hi = -s_lo
        yy_arg_hi = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)

        f_vals = {}
        for kp, (c0_i, cth_i, cph_i) in mh_int.items():
            f0_lo, _ = eval_series_int(c0_i, x_lo, x_lo, is_even=False)
            _, fth_hi = eval_series_int(cth_i, x_hi, x_hi, is_even=True)
            fph_lo, _ = eval_series_int(cph_i, x_lo, x_lo, is_even=False)
            f_vals[kp] = (f0_lo, fth_hi, fph_lo)

        eng_lo_i = 0
        for c in comps:
            kind = c["kind"]
            if kind in ("auto_singlet", "d2_unif"):
                eng_lo_i += imul_lo(c["w_lo_i"], D_SCALE // 2)
            else:
                f0_lo, fth_hi, fph_lo = f_vals[c["kappa"]]
                e2_i = exp2lam_lo_i[c["lam"]]
                nyy_lo_i = imul_lo(c["cp2_lo_i"], fph_lo) - imul_hi(c["sp2_hi_i"], fth_hi)
                if nyy_lo_i < 0:
                    p_yy_hi_i = to_hi_i(unif_cdf_exact(yy_arg_hi, c["a"], c["b"]))
                    om_e2_hi_i = D_SCALE - e2_i
                    yy_lo_i = -imul_hi(imul_hi(p_yy_hi_i, om_e2_hi_i), -nyy_lo_i)
                else:
                    yy_lo_i = 0
                e_comm_i = (D_SCALE + imul_lo(e2_i, f0_lo) + yy_lo_i) // 2
                if kind == "hyb_ps":
                    e1_i = exp1lam_lo_i[c["lam"]]
                    e_3b_i = (D_SCALE + imul_lo(imul_lo(c["c_lo_i"], e1_i), f0_lo)) // 2
                    e_3c_i = (D_SCALE + imul_lo(c["c2_lo_i"], f0_lo)) // 2
                    e_m_i = e_comm_i
                    if e_3b_i < e_m_i:
                        e_m_i = e_3b_i
                    if e_3c_i < e_m_i:
                        e_m_i = e_3c_i
                else:
                    e_m_i = e_comm_i
                eng_lo_i += imul_lo(c["w_lo_i"], e_m_i)

        sdp_hi_i = to_hi_i((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return Fraction(eng_lo_i - imul_hi(claimed_hi_i, sdp_hi_i), D_SCALE)

    def eval_r3_subinterval_lb(s_lo, s_hi):
        """Exact lower bound on [0, 1/3]."""
        x_hi = s_hi
        yy_arg_hi = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)

        f_vals = {}
        for kp, (c0_i, cth_i, cph_i) in mh_int.items():
            _, f0_hi = eval_series_int(c0_i, x_hi, x_hi, is_even=False)
            _, fth_hi = eval_series_int(cth_i, x_hi, x_hi, is_even=True)
            _, fph_hi = eval_series_int(cph_i, x_hi, x_hi, is_even=False)
            f_vals[kp] = (f0_hi, fth_hi, fph_hi)

        eng_lo_i = 0
        for c in comps:
            kind = c["kind"]
            if kind in ("auto_singlet", "d2_unif"):
                eng_lo_i += imul_lo(c["w_lo_i"], D_SCALE // 2)
            else:
                f0_hi, fth_hi, fph_hi = f_vals[c["kappa"]]
                e2_i = exp2lam_lo_i[c["lam"]]
                nyy_lo_i = -imul_hi(c["sp2_hi_i"], fth_hi) - imul_hi(c["cp2_hi_i"], fph_hi)
                p_yy_hi_i = to_hi_i(unif_cdf_exact(yy_arg_hi, c["a"], c["b"]))
                om_e2_hi_i = D_SCALE - e2_i
                yy_lo_i = -imul_hi(imul_hi(p_yy_hi_i, om_e2_hi_i), -nyy_lo_i) if nyy_lo_i < 0 else 0
                e_comm_i = (D_SCALE - f0_hi + yy_lo_i) // 2
                if kind == "hyb_ps":
                    # In R3, E_3b >= (1 - f0)/2 >= E_comm and E_3c >= (1 - f0)/2 >= E_comm; still take explicit min!
                    e_prod_i = (D_SCALE - f0_hi) // 2
                    e_m_i = e_comm_i if e_comm_i < e_prod_i else e_prod_i
                else:
                    e_m_i = e_comm_i
                eng_lo_i += imul_lo(c["w_lo_i"], e_m_i)

        sdp_hi_i = to_hi_i((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return Fraction(eng_lo_i - imul_hi(claimed_hi_i, sdp_hi_i), D_SCALE)

    sorted_pts = sorted(breakpoints)
    if sorted_pts[0] != Fraction(-1) or sorted_pts[-1] != Fraction(1, 3):
        raise ValueError("Breakpoints must cover [-1, 1/3]")

    # Verify every strict jump boundary point explicitly in exact point_mode!
    min_margin = None
    for s_pt in sorted(strict_left_jump_pts):
        m_pt = eval_r1_subinterval_lb(s_pt, s_pt, point_mode=True)
        if m_pt <= 0:
            raise ValueError(f"Point check failed at boundary s={s_pt}: margin={m_pt}")
        if min_margin is None or m_pt < min_margin:
            min_margin = m_pt

    leaves = {"R1": 0, "R2": 0, "R3": 0}
    max_depth = 24
    covered_right = Fraction(-1)

    for i in range(len(sorted_pts) - 1):
        seg_lo = sorted_pts[i]
        seg_hi = sorted_pts[i + 1]
        if seg_hi <= Fraction(-1, 3):
            reg = "R1"
        elif seg_hi <= Fraction(0):
            reg = "R2"
        else:
            reg = "R3"

        stack = [(seg_lo, seg_hi, 0)]
        while stack:
            lo, hi, depth = stack.pop()
            if reg == "R1":
                margin = eval_r1_subinterval_lb(lo, hi, point_mode=False)
            elif reg == "R2":
                margin = eval_r2_subinterval_lb(lo, hi)
            else:
                margin = eval_r3_subinterval_lb(lo, hi)

            if margin > 0:
                if lo != covered_right:
                    raise RuntimeError(f"Gap detected in tiling: {lo} != {covered_right}")
                covered_right = hi
                leaves[reg] += 1
                if min_margin is None or margin < min_margin:
                    min_margin = margin
            else:
                if depth >= max_depth:
                    raise ValueError(f"Certification FAILED in {reg} on [{lo}, {hi}]: margin={margin}")
                mid = (lo + hi) * Fraction(1, 2)
                stack.append((mid, hi, depth + 1))
                stack.append((lo, mid, depth + 1))

    if covered_right != Fraction(1, 3):
        raise RuntimeError(f"Incomplete coverage: ended at {covered_right} != 1/3")

    return {
        "verifier": "V1_decimal_1e26_machin_dfs",
        "claimed_lb": claimed_lb,
        "leaves": leaves,
        "total_leaves": leaves["R1"] + leaves["R2"] + leaves["R3"],
        "min_margin_scaled_1e12": (min_margin.numerator * 10**12) // min_margin.denominator,
        "num_components": len(comps),
        "num_breakpoints": len(sorted_pts),
    }


def main():
    ap = argparse.ArgumentParser(description="Zero-float exact rational verifier V1 for C_50a")
    ap.add_argument("cert_path", help="Path to exact rational certificate JSON")
    args = ap.parse_args()
    cert, sha256 = load_strict_json(args.cert_path)
    res = verify_certificate(cert)
    lb = res["claimed_lb"]
    dec_12 = (lb.numerator * 10**12) // lb.denominator
    print(f"[V1 PASS] cert_sha256={sha256}")
    print(f"[V1 PASS] C_50a >= {lb.numerator}/{lb.denominator} = 0.{dec_12:012d}")
    print(
        f"[V1 PASS] components={res['num_components']} breakpoints={res['num_breakpoints']} "
        f"leaves={res['total_leaves']} (R1={res['leaves']['R1']}, R2={res['leaves']['R2']}, R3={res['leaves']['R3']}) "
        f"min_margin>={res['min_margin_scaled_1e12']}e-12"
    )


if __name__ == "__main__":
    main()
