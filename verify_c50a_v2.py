#!/usr/bin/env python3
"""Verifier V2 (Algorithmically Independent: Binary Dyadic 2^96, Stormer-Gauss pi,
Range-Reduced Squaring exp(-x), Reverse Horner Series, Bit-Operator Pauli Checks,
Right-to-Left Interval Coverage) for C_50a (Quantum Max Cut).

Zero shared code with verify_c50a_v1.py.
Pure Python 3 stdlib ONLY: ZERO floats, ZERO '/' ast.Div, ZERO assert, strict JSON guards.
"""

import argparse
from collections import deque
from fractions import Fraction
from functools import lru_cache
import hashlib
import json


BITS = 96
ONE_DY = 1 << BITS
MASK_DY = ONE_DY - 1
COEFF_BITS = 104
ONE_COEFF = 1 << COEFF_BITS


def forbid_float(tok):
    raise ValueError(f"Forbidden float literal in JSON: {tok!r}")


def forbid_const(tok):
    raise ValueError(f"Forbidden non-finite constant in JSON: {tok!r}")


def read_exact_json(path):
    with open(path, "rb") as fh:
        payload = fh.read()
    sha = hashlib.sha256(payload).hexdigest()
    obj = json.loads(
        payload.decode("utf-8"),
        parse_float=forbid_float,
        parse_constant=forbid_const,
    )
    return obj, sha


def rdiv(a, b):
    """Exact Fraction division a / b without ast.Div."""
    if b == 0:
        raise ValueError("Zero denominator in rdiv")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def dy_lo(fr):
    return (fr.numerator << BITS) // fr.denominator


def dy_hi(fr):
    return ((fr.numerator << BITS) + fr.denominator - 1) // fr.denominator


def dy_mul_lo(a, b):
    return (a * b) >> BITS


def dy_mul_hi(a, b):
    return (a * b + MASK_DY) >> BITS


def exact_isqrt_checked(n):
    """Integer square root with explicit exact post-condition r^2 <= n < (r+1)^2."""
    if n < 0:
        raise ValueError("Negative radicand")
    if n == 0:
        return 0
    # Binary restoring square root (distinct algorithm from Newton isqrt)
    bit = 1 << ((n.bit_length() - 1) & ~1)
    rem = n
    res = 0
    while bit != 0:
        if rem >= res + bit:
            rem -= res + bit
            res = (res >> 1) + bit
        else:
            res >>= 1
        bit >>= 2
    if not (res * res <= n < (res + 1) * (res + 1)):
        raise RuntimeError("Integer sqrt post-condition failed")
    return res


def check_pauli_triangle_bitops(corrupt_sign=False):
    """Verify D = 3I + T12 + T13 + T23 is Hermitian and D^2 = 6D using direct bit-action on |000>..|111>."""
    # Action of Pauli p in (0=I, 1=X, 2=Y, 3=Z) on single bit b in {0, 1}: returns (new_b, (re, im))
    def pauli_bit(p, b):
        if p == 0:
            return b, (1, 0)
        if p == 1:
            return b ^ 1, (1, 0)
        if p == 2:
            if corrupt_sign:
                return b ^ 1, (0, 1)
            return b ^ 1, (0, 1) if b == 0 else (0, -1)
        return b, (1, 0) if b == 0 else (-1, 0)

    def cmul(u, v):
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    # Build 8x8 matrix D directly by applying each 3-qubit Pauli word to basis ket |col>
    D = [[(0, 0)] * 8 for _ in range(8)]
    for col in range(8):
        D[col][col] = (3, 0)
    words = [
        (1, 1, 0), (2, 2, 0), (3, 3, 0),
        (1, 0, 1), (2, 0, 2), (3, 0, 3),
        (0, 1, 1), (0, 2, 2), (0, 3, 3),
    ]
    for p2, p1, p0 in words:
        for col in range(8):
            b2 = (col >> 2) & 1
            b1 = (col >> 1) & 1
            b0 = col & 1
            nb2, c2 = pauli_bit(p2, b2)
            nb1, c1 = pauli_bit(p1, b1)
            nb0, c0 = pauli_bit(p0, b0)
            row = (nb2 << 2) | (nb1 << 1) | nb0
            amp = cmul(cmul(c2, c1), c0)
            cur = D[row][col]
            D[row][col] = (cur[0] + amp[0], cur[1] + amp[1])

    for r in range(8):
        for c in range(8):
            if D[r][c][0] != D[c][r][0] or D[r][c][1] != -D[c][r][1]:
                raise ValueError(f"V2: D not Hermitian at ({r},{c})")
            acc_re = 0
            acc_im = 0
            for k in range(8):
                pr = cmul(D[r][k], D[k][c])
                acc_re += pr[0]
                acc_im += pr[1]
            if (acc_re, acc_im) != (6 * D[r][c][0], 6 * D[r][c][1]):
                raise ValueError(f"V2: D^2 != 6D at ({r},{c})")
    return True


def check_bell_rank1_bitops(corrupt_bell=False):
    """Independent verification of 4x4 Bell-basis operators via explicit ket action on the 4 Bell kets."""
    # Integer-scaled Bell kets (norm^2 = 2 each) in computational basis (|00>, |01>, |10>, |11>):
    kets = [
        [(0, 0), (1, 0), (-1, 0), (0, 0)],   # |Psi->
        [(1, 0), (0, 0), (0, 0), (1, 0)],    # |Phi+>
        [(1, 0), (0, 0), (0, 0), (-1, 0)],   # |Phi->
        [(0, 0), (1, 0), (1, 0), (0, 0)],    # |Psi+>
    ]

    def cmul(u, v):
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    def inner(bra, ket):
        re_s, im_s = 0, 0
        for a, b in zip(bra, ket):
            p = cmul((a[0], -a[1]), b)
            re_s += p[0]
            im_s += p[1]
        return (re_s, im_s)

    def apply_2q(p1, p0, vec):
        def pb(p, b):
            if p == 0:
                return b, (1, 0)
            if p == 1:
                if corrupt_bell:
                    return b ^ 1, (-1, 0) if b == 0 else (1, 0)
                return b ^ 1, (1, 0)
            if p == 2:
                return b ^ 1, (0, 1) if b == 0 else (0, -1)
            return b, (1, 0) if b == 0 else (-1, 0)
        out = [(0, 0)] * 4
        for idx in range(4):
            b1, b0 = (idx >> 1) & 1, idx & 1
            nb1, c1 = pb(p1, b1)
            nb0, c0 = pb(p0, b0)
            nidx = (nb1 << 1) | nb0
            amp = cmul(cmul(c1, c0), vec[idx])
            out[nidx] = (out[nidx][0] + amp[0], out[nidx][1] + amp[1])
        return out

    def bell_matrix_of_sum(terms):
        # terms: list of (coeff_int, p1, p0); returns 4x4 matrix <ket_i | M | ket_j> (scaled by 2)
        M = [[(0, 0)] * 4 for _ in range(4)]
        for j in range(4):
            img = [(0, 0)] * 4
            for coef, p1, p0 in terms:
                v = apply_2q(p1, p0, kets[j])
                for t in range(4):
                    img[t] = (img[t][0] + coef * v[t][0], img[t][1] + coef * v[t][1])
            for i in range(4):
                M[i][j] = inner(kets[i], img)
        return M

    # 1. Orthogonality <ket_i | ket_j> = 2 delta_ij
    for i in range(4):
        for j in range(4):
            if inner(kets[i], kets[j]) != ((2, 0) if i == j else (0, 0)):
                raise ValueError("V2: Bell ket orthogonality failed")

    # 2. 2*H = I - XX - YY - ZZ => scaled matrix must be diag(8, 0, 0, 0)
    M_2H = bell_matrix_of_sum([(1, 0, 0), (-1, 1, 1), (-1, 2, 2), (-1, 3, 3)])
    for i in range(4):
        for j in range(4):
            if M_2H[i][j] != ((8, 0) if (i == 0 and j == 0) else (0, 0)):
                raise ValueError(f"V2: Bell 2H failed at ({i},{j})")

    # 3. Z1 + Z2 => only (1,2)=(2,1)=(4,0)
    M_Zp = bell_matrix_of_sum([(1, 3, 0), (1, 0, 3)])
    for i in range(4):
        for j in range(4):
            exp = (4, 0) if ((i == 1 and j == 2) or (i == 2 and j == 1)) else (0, 0)
            if M_Zp[i][j] != exp:
                raise ValueError(f"V2: Bell Z1+Z2 failed at ({i},{j})")

    # 4. X1 - X2 => only (0,2)=(2,0)=(-4,0)
    M_Xm = bell_matrix_of_sum([(1, 1, 0), (-1, 0, 1)])
    for i in range(4):
        for j in range(4):
            exp = (-4, 0) if ((i == 0 and j == 2) or (i == 2 and j == 0)) else (0, 0)
            if M_Xm[i][j] != exp:
                raise ValueError(f"V2: Bell X1-X2 failed at ({i},{j})")

    # 5. Z1 - Z2 and X1 + X2 vanish on 3x3 span{|Psi->, |Phi+>, |Phi->}
    M_Zm = bell_matrix_of_sum([(1, 3, 0), (-1, 0, 3)])
    M_Xp = bell_matrix_of_sum([(1, 1, 0), (1, 0, 1)])
    M_Y1 = bell_matrix_of_sum([(1, 2, 0)])
    M_Y2 = bell_matrix_of_sum([(1, 0, 2)])
    for i in range(3):
        for j in range(3):
            if M_Zm[i][j] != (0, 0) or M_Xp[i][j] != (0, 0):
                raise ValueError(f"V2: Bell orthogonal Pauli leak at ({i},{j})")
            if M_Y1[i][j][0] != 0 or M_Y2[i][j][0] != 0:
                raise ValueError(f"V2: Bell Y real-part leak at ({i},{j})")
    return True


@lru_cache(None)
def fact(n):
    acc = 1
    for i in range(2, n + 1):
        acc *= i
    return acc


@lru_cache(None)
def ncr(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num, den = 1, 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


@lru_cache(None)
def dfact(n):
    if n <= 0:
        return 1
    acc = 1
    for k in range(n, 0, -2):
        acc *= k
    return acc


def atan_recip_iv(m, n_pairs):
    """Exact alternating enclosure for arctan(1/m) using n_pairs (+/-) pairs."""
    inv = Fraction(1, m)
    inv2 = inv * inv
    cur = inv
    acc = Fraction(0)
    lo = Fraction(0)
    hi = Fraction(1)
    for k in range(2 * n_pairs):
        term = cur * Fraction(1, 2 * k + 1)
        if k % 2 == 0:
            acc += term
            hi = acc
        else:
            acc -= term
            lo = acc
        cur *= inv2
    return lo, hi


@lru_cache(None)
def pi_stormer_gauss_iv():
    """Independent 3-term Gauss/Stormer pi formula: pi = 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239)."""
    a_lo, a_hi = atan_recip_iv(18, 16)
    b_lo, b_hi = atan_recip_iv(57, 12)
    c_lo, c_hi = atan_recip_iv(239, 9)
    return 48 * a_lo + 32 * b_lo - 20 * c_hi, 48 * a_hi + 32 * b_hi - 20 * c_lo


@lru_cache(None)
def exp_neg_squaring_dy(x_frac):
    """Independent exp(-x) for 0 <= x <= 1 via 4-step range reduction u = x/16, alternating Taylor, then 4 squarings."""
    if x_frac < 0 or x_frac > 1:
        raise ValueError(f"V2: exp_neg out of [0,1]: {x_frac}")
    if x_frac == 0:
        return ONE_DY, ONE_DY
    # u = x / 16 <= 1/16 => 16 terms give u^16 / 16! < 2^-108 << 2^-96!
    u = x_frac * Fraction(1, 16)
    u_lo = dy_lo(u)
    u_hi = dy_hi(u)
    # Alternating series for exp(-u):
    #   For lower bound, evaluate at u_hi (since exp(-u) is decreasing);
    #   For upper bound, evaluate at u_lo.
    n_terms = 16
    t_hi_lo, t_hi_hi = ONE_DY, ONE_DY
    t_lo_lo, t_lo_hi = ONE_DY, ONE_DY
    s_lo = 0
    s_hi = 0
    for k in range(n_terms):
        if k % 2 == 0:
            s_lo += t_hi_lo
            s_hi += t_lo_hi
        else:
            s_lo -= t_hi_hi
            if k < n_terms - 1:
                s_hi -= t_lo_lo
        den_k = (k + 1) << BITS
        t_hi_lo = (t_hi_lo * u_hi) // den_k
        t_hi_hi = (t_hi_hi * u_hi + den_k - 1) // den_k
        t_lo_lo = (t_lo_lo * u_lo) // den_k
        t_lo_hi = (t_lo_hi * u_lo + den_k - 1) // den_k
    if s_lo < 0:
        s_lo = 0
    # Square 4 times to recover exp(-16*u) = exp(-x)
    for _ in range(4):
        s_lo = dy_mul_lo(s_lo, s_lo)
        s_hi = dy_mul_hi(s_hi, s_hi)
    return s_lo, s_hi


def sqrt_dy_lo(rad_dy):
    """Exact dyadic lower bound on sqrt(rad_dy / 2^BITS) scaled by 2^BITS."""
    if rad_dy <= 0:
        return 0
    return exact_isqrt_checked(rad_dy << BITS)


def trim_dy_iv(lo, hi, bits=COEFF_BITS):
    sc = 1 << bits
    a = (lo.numerator * sc) // lo.denominator
    b = (hi.numerator * sc + hi.denominator - 1) // hi.denominator
    return Fraction(a, sc), Fraction(b, sc)


@lru_cache(None)
def wallis_pair(a, b):
    if a % 2 == 0 and b % 2 == 0:
        return Fraction(dfact(a - 1) * dfact(b - 1), 2 * dfact(a + b)), True
    if a % 2 == 1 and b % 2 == 1:
        return Fraction(fact((a - 1) // 2) * fact((b - 1) // 2), 2 * fact((a + b) // 2)), False
    return Fraction(dfact(a - 1) * dfact(b - 1), dfact(a + b)), False


@lru_cache(None)
def mh_coeffs_dyadic(kappa_fr, k_max, r_wallis):
    pi_lo, pi_hi = pi_stormer_gauss_iv()
    eta2 = Fraction(1) - kappa_fr * kappa_fr
    if not (0 <= eta2 < 1):
        raise ValueError(f"V2: kappa out of (0,1]: {kappa_fr}")

    w_bin = []
    ep = Fraction(1)
    for r in range(r_wallis + 1):
        w_bin.append(Fraction(ncr(2 * r, r), 1 << (2 * r)) * ep)
        ep *= eta2
    tail_f = Fraction(0) if eta2 == 0 else rdiv(w_bin[r_wallis], Fraction(1) - eta2)
    r_cnt = 1 if eta2 == 0 else r_wallis

    ang_memo = {}

    def ang_iv(a, b):
        key = (a, b)
        if key in ang_memo:
            return ang_memo[key]
        rs, ps = Fraction(0), Fraction(0)
        for r in range(r_cnt):
            v, has_pi = wallis_pair(a, b + 2 * r)
            if has_pi:
                ps += w_bin[r] * v
            else:
                rs += w_bin[r] * v
        lo = rs + ps * pi_lo
        hi = rs + ps * pi_hi
        if tail_f > 0:
            tv, thp = wallis_pair(a, b + 2 * r_wallis)
            hi += tail_f * tv * (pi_hi if thp else Fraction(1))
        out = trim_dy_iv(lo, hi, COEFF_BITS)
        ang_memo[key] = out
        return out

    h_polys = []
    for n in range(k_max + 1):
        d = {}
        for k in range(n // 2 + 1):
            deg = n - 2 * k
            d[deg] = Fraction(((-1) ** k) * fact(n), (1 << k) * fact(k) * fact(deg))
        h_polys.append(d)

    l0 = [{j: Fraction(((-1) ** j) * ncr(p, p - j), fact(j)) for j in range(p + 1)} for p in range(k_max // 2 + 1)]
    l1 = [{j: Fraction(((-1) ** j) * ncr(p + 1, p - j), fact(j)) for j in range(p + 1)} for p in range(k_max // 2 + 1)]

    def rad_c(d):
        if d % 2 == 0:
            return Fraction(dfact(d + 1))
        m = (d + 1) // 2
        return Fraction((1 << m) * fact(m))

    def proj2(p, m_mode, nz, sp, cp, cf):
        lp = l0[p] if m_mode == 0 else l1[p]
        hp = h_polys[nz]
        k_deg = 2 * p + m_mode + nz
        tot_lo, tot_hi = Fraction(0), Fraction(0)
        for j, cj in lp.items():
            cl = cj * Fraction(1, 1 << j)
            for dz, cz in hp.items():
                sc = cf * cl * cz * rad_c(2 * j + m_mode + dz)
                alo, ahi = ang_iv(2 * j + m_mode + sp + 1, dz + cp)
                if sc >= 0:
                    tot_lo += sc * alo
                    tot_hi += sc * ahi
                else:
                    tot_lo += sc * ahi
                    tot_hi += sc * alo
        if tot_lo >= 0:
            sq_lo, sq_hi = tot_lo * tot_lo, tot_hi * tot_hi
        elif tot_hi <= 0:
            sq_lo, sq_hi = tot_hi * tot_hi, tot_lo * tot_lo
        else:
            m = -tot_lo if -tot_lo > tot_hi else tot_hi
            sq_lo, sq_hi = Fraction(0), m * m
        norm = Fraction(1, fact(nz))
        if m_mode == 1:
            norm *= Fraction(1, 2 * (p + 1))
        sq_lo *= norm
        sq_hi *= norm
        if k_deg % 2 == 1:
            sq_lo *= rdiv(Fraction(2), pi_hi)
            sq_hi *= rdiv(Fraction(2), pi_lo)
        return trim_dy_iv(sq_lo, sq_hi, BITS)

    c0 = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    cth = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    for k in range(k_max + 1):
        for p in range(k // 2 + 1):
            nz = k - 2 * p
            if nz % 2 == 1:
                a, b = proj2(p, 0, nz, 0, 1, kappa_fr)
                c0[k] = (c0[k][0] + a, c0[k][1] + b)
            if nz % 2 == 0:
                a, b = proj2(p, 0, nz, 1, 0, Fraction(-1))
                cth[k] = (cth[k][0] + a, cth[k][1] + b)
        if k >= 1:
            for p in range((k - 1) // 2 + 1):
                nz = k - 1 - 2 * p
                if nz % 2 == 0:
                    a, b = proj2(p, 1, nz, 1, 0, Fraction(1))
                    c0[k] = (c0[k][0] + a, c0[k][1] + b)
                if nz % 2 == 1:
                    a, b = proj2(p, 1, nz, 0, 1, kappa_fr)
                    cth[k] = (cth[k][0] + a, cth[k][1] + b)

    cph = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    poch = Fraction(1)
    for m in range(k_max // 2 + 1):
        k = 2 * m + 1
        if k > k_max:
            break
        if m > 0:
            poch *= Fraction(2 * m - 1, 2)
        rat = (poch * poch) * Fraction(1, 4 * fact(m) * fact(m + 1))
        cph[k] = trim_dy_iv(rat * pi_lo, rat * pi_hi, BITS)

    c0_dy = [(dy_lo(a), dy_hi(b)) for a, b in c0]
    cth_dy = [(dy_lo(a), dy_hi(b)) for a, b in cth]
    cph_dy = [(dy_lo(a), dy_hi(b)) for a, b in cph]
    return tuple(c0_dy), tuple(cth_dy), tuple(cph_dy)


def eval_series_horner_dy(coeffs_dy, k_max, x_fr, is_even):
    """Independent reverse-Horner evaluation of sum c_k x^k in binary dyadic 2^96 with Parseval tail."""
    x_lo = dy_lo(x_fr)
    x_hi = dy_hi(x_fr)
    x2_lo = dy_mul_lo(x_lo, x_lo)
    x2_hi = dy_mul_hi(x_hi, x_hi)
    start = 0 if is_even else 1
    top_k = k_max if (k_max % 2 == start) else (k_max - 1)

    # Parseval tail: rem = 1 - sum_{k<=top_k} c_k_lo; tail <= rem * x^(top_k + 2)
    sum_lo = 0
    for k in range(start, top_k + 1, 2):
        sum_lo += coeffs_dy[k][0]
    rem = ONE_DY - sum_lo
    acc_lo = 0
    acc_hi = rem if rem > 0 else 0
    # Start Horner from tail degree top_k + 2 down to start
    if acc_hi > 0:
        acc_hi = dy_mul_hi(acc_hi, x2_hi)
    for k in range(top_k, start - 1, -2):
        c_lo, c_hi = coeffs_dy[k]
        acc_lo = c_lo + (0 if k == top_k else dy_mul_lo(acc_lo, x2_lo))
        acc_hi = c_hi + (acc_hi if k == top_k else dy_mul_hi(acc_hi, x2_hi))
    if not is_even:
        acc_lo = dy_mul_lo(acc_lo, x_lo)
        acc_hi = dy_mul_hi(acc_hi, x_hi)
    return acc_lo, acc_hi


def parse_pair(pair, tag):
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError(f"V2: {tag} must be [num, den]")
    if isinstance(pair[0], bool) or isinstance(pair[1], bool):
        raise ValueError(f"V2: {tag} cannot be bool")
    if not isinstance(pair[0], int) or not isinstance(pair[1], int):
        raise ValueError(f"V2: {tag} must be exact ints")
    if pair[1] <= 0:
        raise ValueError(f"V2: {tag} denominator <= 0")
    return Fraction(pair[0], pair[1])


def check_triple(tr, tag):
    if not isinstance(tr, list) or len(tr) != 3:
        raise ValueError(f"V2: {tag} must be 3-list")
    for x in tr:
        if isinstance(x, bool) or not isinstance(x, int):
            raise ValueError(f"V2: {tag} entries must be int")
    a, b, c = tr
    if a <= 0 or b <= 0 or c <= 0 or a * a + b * b != c * c:
        raise ValueError(f"V2: {tag} failed a^2 + b^2 == c^2")
    return a, b, c


def cdf_unif(t, a, b):
    if t <= a:
        return Fraction(0)
    if t >= b:
        return Fraction(1)
    return rdiv(t - a, b - a)


def verify_certificate_v2(cert, corrupt_pauli=False, corrupt_bell=False):
    check_pauli_triangle_bitops(corrupt_sign=corrupt_pauli)
    check_bell_rank1_bitops(corrupt_bell=corrupt_bell)

    if not isinstance(cert, dict):
        raise ValueError("V2: certificate must be dict")
    claimed = parse_pair(cert["claimed_lb"], "claimed_lb")
    if not (Fraction(0) < claimed < Fraction(1)):
        raise ValueError("V2: claimed_lb out of (0,1)")

    w_den = cert["weight_den"]
    k_max = cert["k_max"]
    r_wallis = cert["r_wallis"]
    for nm, val in (("weight_den", w_den), ("k_max", k_max), ("r_wallis", r_wallis)):
        if isinstance(val, bool) or not isinstance(val, int):
            raise ValueError(f"V2: {nm} must be int")
    if w_den <= 0 or k_max < 12 or r_wallis < 24:
        raise ValueError("V2: invalid weight_den/k_max/r_wallis")

    def_frame = cert.get("pythagorean_frame")
    if def_frame is not None:
        check_triple(def_frame, "pythagorean_frame")

    raw_comps = cert.get("components")
    if not isinstance(raw_comps, list) or len(raw_comps) == 0:
        raise ValueError("V2: empty components")

    comps = []
    w_tot = 0
    kappas = set()
    bps = {Fraction(-1), Fraction(-2, 3), Fraction(-1, 3), Fraction(0), Fraction(1, 3)}
    jump_pts = {Fraction(-2, 3)}

    for idx, rc in enumerate(raw_comps):
        if not isinstance(rc, dict) or "kind" not in rc:
            raise ValueError(f"V2: malformed component {idx}")
        kind = rc["kind"]
        wn = rc["weight_num"]
        if isinstance(wn, bool) or not isinstance(wn, int) or wn <= 0:
            raise ValueError(f"V2: component {idx} weight_num invalid")
        w_tot += wn
        w_fr = Fraction(wn, w_den)
        w_lo = dy_lo(w_fr)

        if kind == "auto_singlet":
            comps.append({"kind": "auto_singlet", "w_lo": w_lo})
        elif kind == "d2_unif":
            ta = parse_pair(rc["tau_a"], f"c{idx}.tau_a")
            tb = parse_pair(rc["tau_b"], f"c{idx}.tau_b")
            if not (Fraction(1, 3) <= ta < tb <= Fraction(1, 2)):
                raise ValueError(f"V2: c{idx} invalid d2_unif [{ta}, {tb}]")
            if 3 * ta < Fraction(1):
                raise ValueError(f"V2: c{idx} violates Delta<=2 bound")
            comps.append({"kind": "d2_unif", "ta": ta, "tb": tb, "w_lo": w_lo})
            for t in (ta, tb, Fraction(1) - ta, Fraction(1) - tb):
                sp = -(Fraction(1) + 2 * t) * Fraction(1, 3)
                if Fraction(-1) <= sp <= Fraction(1, 3):
                    bps.add(sp)
        elif kind in ("exp_unif", "hyb_ps"):
            kp = parse_pair(rc["kappa"], f"c{idx}.kappa")
            if not (Fraction(0) < kp <= Fraction(1)):
                raise ValueError(f"V2: c{idx} kappa out of (0,1]")
            kappas.add(kp)
            pa, pb, pc = check_triple(rc.get("frame", def_frame), f"c{idx}.frame")
            lam = parse_pair(rc["lam"], f"c{idx}.lam")
            a = parse_pair(rc["a"], f"c{idx}.a")
            b = parse_pair(rc["b"], f"c{idx}.b")
            if not (Fraction(0) < lam <= Fraction(1, 2)):
                raise ValueError(f"V2: c{idx} lam out of (0,1/2]")
            if not (Fraction(0) < a < b <= Fraction(1, 2)):
                raise ValueError(f"V2: c{idx} bin [{a},{b}] invalid")
            item = {
                "kind": kind, "kp": kp, "lam": lam, "a": a, "b": b, "w_lo": w_lo,
                "s2p_lo": dy_lo(Fraction(2 * pa * pb, pc * pc)),
                "sp2_hi": dy_hi(Fraction(pa * pa, pc * pc)),
                "cp2_lo": dy_lo(Fraction(pb * pb, pc * pc)),
                "cp2_hi": dy_hi(Fraction(pb * pb, pc * pc)),
            }
            for t in (a, b):
                for sp in (
                    -(Fraction(1) + 2 * t) * Fraction(1, 3),
                    -(Fraction(1) + 2 * (Fraction(1) - t)) * Fraction(1, 3),
                    (4 * t - Fraction(1)) * Fraction(1, 3),
                ):
                    if Fraction(-1) <= sp <= Fraction(1, 3):
                        bps.add(sp)
            if kind == "hyb_ps":
                tau = parse_pair(rc["tau"], f"c{idx}.tau")
                if not (Fraction(1, 2) <= tau < Fraction(1)):
                    raise ValueError(f"V2: c{idx} hyb_ps tau out of [1/2,1)")
                cn, sn, cd = check_triple(rc["bloch_triple"], f"c{idx}.bloch_triple")
                c_fr = Fraction(cn, cd)
                sc_fr = Fraction(sn, cd)
                item["tau"] = tau
                item["s_tau"] = -(Fraction(1) + 2 * tau) * Fraction(1, 3)
                item["s_1mtau"] = -(Fraction(1) + 2 * (Fraction(1) - tau)) * Fraction(1, 3)
                item["c_lo"] = dy_lo(c_fr)
                item["c2_lo"] = dy_lo(c_fr * c_fr)
                item["op_sc_lo"] = dy_lo(Fraction(1) + sc_fr)
                bps.add(item["s_tau"])
                bps.add(item["s_1mtau"])
                jump_pts.add(item["s_tau"])
            comps.append(item)
        else:
            raise ValueError(f"V2: unknown kind {kind!r}")

    if w_tot != w_den:
        raise ValueError(f"V2: weight sum {w_tot} != {w_den}")

    mh = {kp: mh_coeffs_dyadic(kp, k_max, r_wallis) for kp in sorted(kappas)}
    e1_lam = {}
    e2_lam = {}
    for c in comps:
        if c["kind"] in ("exp_unif", "hyb_ps") and c["lam"] not in e2_lam:
            e1_lam[c["lam"]] = exp_neg_squaring_dy(c["lam"])[0]
            e2_lam[c["lam"]] = exp_neg_squaring_dy(2 * c["lam"])[0]

    claimed_hi = dy_hi(claimed)

    def comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache):
        lam = c["lam"]
        if lam not in ecache:
            e1_lo = exp_neg_squaring_dy(lam * omz_hi)[0]
            e2_lo = dy_mul_lo(e1_lo, e1_lo)
            e2z_hi = exp_neg_squaring_dy(2 * lam * z_lo)[1]
            rad = ONE_DY - e2z_hi
            sin_lo = 0 if rad <= 0 else sqrt_dy_lo(rad)
            ecache[lam] = (e1_lo, e2_lo, sin_lo)
        e1_lo, e2_lo, sin_lo = ecache[lam]
        p_act = cdf_unif(z_lo, c["a"], c["b"])
        p_lt = cdf_unif(omz_hi, c["a"], c["b"])
        p_free = Fraction(1) - p_lt
        p_both = p_act - p_lt if p_act > p_lt else Fraction(0)
        p_only = p_act - p_both
        pf = dy_lo(p_free)
        pb = dy_lo(p_both)
        po = dy_lo(p_only)
        ec2 = e2_lo + dy_mul_lo(pf, ONE_DY - e2_lo)
        eact = pb + dy_mul_lo(po, e1_lo)
        yx = dy_mul_lo(dy_mul_lo(dy_mul_lo(eact, sin_lo), c["s2p_lo"]), fsum_lo)
        e_comm = (ONE_DY + dy_mul_lo(ec2, f0_lo) + yx) >> 1
        return e_comm, e1_lo, pf

    def r1_margin(s_lo, s_hi, pt_mode=False):
        x_lo = -s_hi
        z_lo = (-Fraction(1) - 3 * s_hi) * Fraction(1, 2)
        omz_hi = Fraction(1) - z_lo
        fv = {}
        for kp, (c0, cth, cph) in mh.items():
            f0_lo = eval_series_horner_dy(c0, k_max, x_lo, False)[0]
            fth_lo = eval_series_horner_dy(cth, k_max, x_lo, True)[0]
            fph_lo = eval_series_horner_dy(cph, k_max, x_lo, False)[0]
            fv[kp] = (f0_lo, fth_lo + fph_lo)
        ecache = {}
        eng = 0
        for c in comps:
            k = c["kind"]
            if k == "auto_singlet":
                act = (z_lo > Fraction(1, 2)) if pt_mode else (s_hi <= Fraction(-2, 3))
                eng += dy_mul_lo(c["w_lo"], (ONE_DY << 1) if act else (ONE_DY >> 1))
            elif k == "d2_unif":
                fz = cdf_unif(z_lo, c["ta"], c["tb"])
                f1mz = cdf_unif(omz_hi, c["ta"], c["tb"])
                efr = Fraction(1, 2) + Fraction(3, 5) * fz + Fraction(9, 10) * (Fraction(1) - f1mz)
                eng += dy_mul_lo(c["w_lo"], dy_lo(efr))
            elif k == "exp_unif":
                f0_lo, fsum_lo = fv[c["kp"]]
                e_c, _, _ = comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                eng += dy_mul_lo(c["w_lo"], e_c)
            else:
                f0_lo, fsum_lo = fv[c["kp"]]
                in_m = (z_lo > c["tau"]) if pt_mode else (s_hi <= c["s_tau"])
                if in_m:
                    em = dy_mul_lo((ONE_DY + f0_lo) >> 1, c["op_sc_lo"])
                else:
                    e_c, e1_lo, pf = comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                    if omz_hi <= c["tau"]:
                        em = e_c
                    else:
                        ec1 = e1_lo + dy_mul_lo(pf, ONE_DY - e1_lo)
                        e3b = (ONE_DY + dy_mul_lo(dy_mul_lo(c["c_lo"], ec1), f0_lo)) >> 1
                        e3c = (ONE_DY + dy_mul_lo(c["c2_lo"], f0_lo)) >> 1
                        em = e_c
                        if e3b < em:
                            em = e3b
                        if e3c < em:
                            em = e3c
                eng += dy_mul_lo(c["w_lo"], em)
        sdp_hi = dy_hi((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng - dy_mul_hi(claimed_hi, sdp_hi)

    def r2_margin(s_lo, s_hi):
        x_lo = -s_hi
        x_hi = -s_lo
        yy_arg = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)
        fv = {}
        for kp, (c0, cth, cph) in mh.items():
            f0_lo = eval_series_horner_dy(c0, k_max, x_lo, False)[0]
            fth_hi = eval_series_horner_dy(cth, k_max, x_hi, True)[1]
            fph_lo = eval_series_horner_dy(cph, k_max, x_lo, False)[0]
            fv[kp] = (f0_lo, fth_hi, fph_lo)
        eng = 0
        for c in comps:
            k = c["kind"]
            if k in ("auto_singlet", "d2_unif"):
                eng += dy_mul_lo(c["w_lo"], ONE_DY >> 1)
            else:
                f0_lo, fth_hi, fph_lo = fv[c["kp"]]
                e2 = e2_lam[c["lam"]]
                nyy = dy_mul_lo(c["cp2_lo"], fph_lo) - dy_mul_hi(c["sp2_hi"], fth_hi)
                if nyy < 0:
                    pyy = dy_hi(cdf_unif(yy_arg, c["a"], c["b"]))
                    yy = -dy_mul_hi(dy_mul_hi(pyy, ONE_DY - e2), -nyy)
                else:
                    yy = 0
                ec = (ONE_DY + dy_mul_lo(e2, f0_lo) + yy) >> 1
                if k == "hyb_ps":
                    e1 = e1_lam[c["lam"]]
                    e3b = (ONE_DY + dy_mul_lo(dy_mul_lo(c["c_lo"], e1), f0_lo)) >> 1
                    e3c = (ONE_DY + dy_mul_lo(c["c2_lo"], f0_lo)) >> 1
                    em = ec
                    if e3b < em:
                        em = e3b
                    if e3c < em:
                        em = e3c
                else:
                    em = ec
                eng += dy_mul_lo(c["w_lo"], em)
        sdp_hi = dy_hi((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng - dy_mul_hi(claimed_hi, sdp_hi)

    def r3_margin(s_lo, s_hi):
        x_hi = s_hi
        yy_arg = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)
        fv = {}
        for kp, (c0, cth, cph) in mh.items():
            f0_hi = eval_series_horner_dy(c0, k_max, x_hi, False)[1]
            fth_hi = eval_series_horner_dy(cth, k_max, x_hi, True)[1]
            fph_hi = eval_series_horner_dy(cph, k_max, x_hi, False)[1]
            fv[kp] = (f0_hi, fth_hi, fph_hi)
        eng = 0
        for c in comps:
            k = c["kind"]
            if k in ("auto_singlet", "d2_unif"):
                eng += dy_mul_lo(c["w_lo"], ONE_DY >> 1)
            else:
                f0_hi, fth_hi, fph_hi = fv[c["kp"]]
                e2 = e2_lam[c["lam"]]
                nyy = -dy_mul_hi(c["sp2_hi"], fth_hi) - dy_mul_hi(c["cp2_hi"], fph_hi)
                pyy = dy_hi(cdf_unif(yy_arg, c["a"], c["b"]))
                yy = -dy_mul_hi(dy_mul_hi(pyy, ONE_DY - e2), -nyy) if nyy < 0 else 0
                ec = (ONE_DY - f0_hi + yy) >> 1
                if k == "hyb_ps":
                    ep = (ONE_DY - f0_hi) >> 1
                    em = ec if ec < ep else ep
                else:
                    em = ec
                eng += dy_mul_lo(c["w_lo"], em)
        sdp_hi = dy_hi((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng - dy_mul_hi(claimed_hi, sdp_hi)

    pts = sorted(bps)
    if pts[0] != Fraction(-1) or pts[-1] != Fraction(1, 3):
        raise ValueError("V2: breakpoints do not span [-1, 1/3]")

    min_m_dy = None
    for s_pt in sorted(jump_pts):
        m = r1_margin(s_pt, s_pt, pt_mode=True)
        if m <= 0:
            raise ValueError(f"V2: boundary point s={s_pt} failed")
        if min_m_dy is None or m < min_m_dy:
            min_m_dy = m

    # Independent RIGHT-TO-LEFT coverage tiling from +1/3 down to -1!
    covered_left = Fraction(1, 3)
    counts = {"R1": 0, "R2": 0, "R3": 0}
    max_depth = 24

    for idx in range(len(pts) - 2, -1, -1):
        seg_lo = pts[idx]
        seg_hi = pts[idx + 1]
        if seg_hi <= Fraction(-1, 3):
            reg = "R1"
        elif seg_hi <= Fraction(0):
            reg = "R2"
        else:
            reg = "R3"

        # Stack ordered so rightmost subinterval pops first (strict right-to-left coverage check!)
        q = deque([(seg_lo, seg_hi, 0)])
        while q:
            lo, hi, depth = q.pop()
            if reg == "R1":
                m = r1_margin(lo, hi, pt_mode=False)
            elif reg == "R2":
                m = r2_margin(lo, hi)
            else:
                m = r3_margin(lo, hi)
            if m > 0:
                if hi != covered_left:
                    raise RuntimeError(f"V2: gap in right-to-left coverage: {hi} != {covered_left}")
                covered_left = lo
                counts[reg] += 1
                if min_m_dy is None or m < min_m_dy:
                    min_m_dy = m
            else:
                if depth >= max_depth:
                    raise ValueError(f"V2: certification FAILED in {reg} on [{lo}, {hi}]")
                mid = (lo + hi) * Fraction(1, 2)
                q.append((lo, mid, depth + 1))
                q.append((mid, hi, depth + 1))

    if covered_left != Fraction(-1):
        raise RuntimeError(f"V2: incomplete right-to-left coverage: ended at {covered_left}")

    return {
        "verifier": "V2_dyadic_2e96_stormer_rtl",
        "claimed_lb": claimed,
        "leaves": counts,
        "total_leaves": counts["R1"] + counts["R2"] + counts["R3"],
        "min_margin_scaled_1e12": (min_m_dy * 10**12) >> BITS,
        "num_components": len(comps),
        "num_breakpoints": len(pts),
    }


def main():
    ap = argparse.ArgumentParser(description="Independent zero-float dyadic verifier V2 for C_50a")
    ap.add_argument("cert_path", help="Path to exact rational certificate JSON")
    args = ap.parse_args()
    cert, sha = read_exact_json(args.cert_path)
    res = verify_certificate_v2(cert)
    lb = res["claimed_lb"]
    dec_12 = (lb.numerator * 10**12) // lb.denominator
    print(f"[V2 PASS] cert_sha256={sha}")
    print(f"[V2 PASS] C_50a >= {lb.numerator}/{lb.denominator} = 0.{dec_12:012d}")
    print(
        f"[V2 PASS] components={res['num_components']} breakpoints={res['num_breakpoints']} "
        f"leaves={res['total_leaves']} (R1={res['leaves']['R1']}, R2={res['leaves']['R2']}, R3={res['leaves']['R3']}) "
        f"min_margin>={res['min_margin_scaled_1e12']}e-12"
    )


if __name__ == "__main__":
    main()
