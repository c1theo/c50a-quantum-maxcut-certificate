#!/usr/bin/env python3
"""Hostile Negative-Control Test Suite for C_50a Verifiers V1 and V2.

Runs:
  - Positive Control 1: Genuine record certificate cert_c50a_col2026.json (78227/125000 = 0.625816) -> BOTH V1 & V2 PASS!
  - 14 Hostile Planted-Error Negative Controls (NC01..NC14) -> ALL 14 MUST BE REJECTED BY BOTH V1 AND V2!

Executes cleanly under: py -3.14 -B -O -I -S test_negative_controls.py
"""

import copy
import json
import os
import sys
import tempfile

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)

import verify_c50a_v1 as v1
import verify_c50a_v2 as v2


def expect_reject(name, fn_v1, fn_v2):
    r1 = False
    e1 = ""
    try:
        fn_v1()
    except Exception as exc:
        r1 = True
        e1 = str(exc)

    r2 = False
    e2 = ""
    try:
        fn_v2()
    except Exception as exc:
        r2 = True
        e2 = str(exc)

    if not r1 or not r2:
        raise RuntimeError(f"NEGATIVE CONTROL FAILED {name}: V1_rejected={r1}, V2_rejected={r2}")
    print(f"  [REJECTED BOTH] {name}: V1=({e1[:60]}) | V2=({e2[:60]})")


def main():
    cert_path = os.path.join(BASE_DIR, "cert_c50a_col2026.json")
    cert, sha = v1.load_strict_json(cert_path)
    cert2, sha2 = v2.read_exact_json(cert_path)
    if sha != sha2:
        raise RuntimeError("SHA-256 mismatch between V1 and V2 loaders")

    print(f"=== POSITIVE CONTROL (Genuine Record Certificate SHA-256={sha[:16]}...) ===")
    res1 = v1.verify_certificate(cert)
    res2 = v2.verify_certificate_v2(cert2)
    if res1["claimed_lb"] != res2["claimed_lb"]:
        raise RuntimeError(f"V1/V2 claimed_lb mismatch: {res1['claimed_lb']} != {res2['claimed_lb']}")
    print(
        f"  [GENUINE PASS] V1 leaves={res1['total_leaves']} (min_margin>={res1['min_margin_scaled_1e12']}e-12) | "
        f"V2 leaves={res2['total_leaves']} (min_margin>={res2['min_margin_scaled_1e12']}e-12)"
    )

    exp_i = next(i for i, c in enumerate(cert["components"]) if c["kind"] == "exp_unif")
    d2_i = next(i for i, c in enumerate(cert["components"]) if c["kind"] == "d2_unif")
    hyb_i = next(i for i, c in enumerate(cert["components"]) if c["kind"] == "hyb_ps")

    print("\n=== 14 HOSTILE NEGATIVE CONTROLS (ALL MUST BE REJECTED BY BOTH V1 AND V2) ===")

    # NC01: Weight sum mismatch
    c01 = copy.deepcopy(cert)
    c01["components"][0]["weight_num"] += 1
    expect_reject("NC01_weight_sum_mismatch", lambda: v1.verify_certificate(c01), lambda: v2.verify_certificate_v2(c01))

    # NC02: Negative weight
    c02 = copy.deepcopy(cert)
    c02["components"][0]["weight_num"] = -1
    c02["components"][1]["weight_num"] += cert["components"][0]["weight_num"] + 1
    expect_reject("NC02_negative_weight", lambda: v1.verify_certificate(c02), lambda: v2.verify_certificate_v2(c02))

    # NC03: Broken Pythagorean tangent frame
    c03 = copy.deepcopy(cert)
    c03["components"][exp_i]["frame"][2] += 1
    expect_reject("NC03_broken_pythagorean_frame", lambda: v1.verify_certificate(c03), lambda: v2.verify_certificate_v2(c03))

    # NC04: Broken Bloch Pythagorean triple in hyb_ps (35^2 + 12^2 != 38^2)
    c04 = copy.deepcopy(cert)
    c04["components"][hyb_i]["bloch_triple"][2] += 1
    expect_reject("NC04_broken_bloch_triple", lambda: v1.verify_certificate(c04), lambda: v2.verify_certificate_v2(c04))

    # NC05: hyb_ps tau < 1/2 (violates star-monogamy matching disjointness!)
    c05 = copy.deepcopy(cert)
    c05["components"][hyb_i]["tau"] = [49, 100]
    expect_reject("NC05_hyb_ps_tau_below_half", lambda: v1.verify_certificate(c05), lambda: v2.verify_certificate_v2(c05))

    # NC06: d2_unif tau_a < 1/3 (violates Delta<=2 & triangle-free!)
    c06 = copy.deepcopy(cert)
    c06["components"][d2_i]["tau_a"] = [3, 10]
    expect_reject("NC06_d2_unif_tau_below_third", lambda: v1.verify_certificate(c06), lambda: v2.verify_certificate_v2(c06))

    # NC07: d2_unif tau_b > 1/2 (violates isolated-edge regime!)
    c07 = copy.deepcopy(cert)
    c07["components"][d2_i]["tau_b"] = [51, 100]
    expect_reject("NC07_d2_unif_tau_above_half", lambda: v1.verify_certificate(c07), lambda: v2.verify_certificate_v2(c07))

    # NC08: Degenerate exp_unif bin (a == b)
    c08 = copy.deepcopy(cert)
    c08["components"][exp_i]["a"] = copy.deepcopy(c08["components"][exp_i]["b"])
    expect_reject("NC08_degenerate_exp_bin", lambda: v1.verify_certificate(c08), lambda: v2.verify_certificate_v2(c08))

    # NC09: exp_unif bin upper endpoint > 1/2
    c09 = copy.deepcopy(cert)
    c09["components"][exp_i]["b"] = [3, 5]
    expect_reject("NC09_exp_bin_exceeds_half", lambda: v1.verify_certificate(c09), lambda: v2.verify_certificate_v2(c09))

    # NC10: Corrupted 8x8 Z[i] Pauli D^2 = 6D sign
    expect_reject(
        "NC10_corrupt_pauli_8x8_D2_6D",
        lambda: v1.verify_certificate(cert, corrupt_pauli=True),
        lambda: v2.verify_certificate_v2(cert, corrupt_pauli=True),
    )

    # NC11: Corrupted 4x4 Z[i] Bell-basis rank-1 partial-singlet sign
    expect_reject(
        "NC11_corrupt_bell_4x4_rank1",
        lambda: v1.verify_certificate(cert, corrupt_bell=True),
        lambda: v2.verify_certificate_v2(cert, corrupt_bell=True),
    )

    # NC12: Overtight false target (claimed_lb = 78228/125000 = 0.625824 > 0.62581652)
    c12 = copy.deepcopy(cert)
    c12["claimed_lb"] = [78228, 125000]
    expect_reject("NC12_overtight_claimed_lb_0.625824", lambda: v1.verify_certificate(c12), lambda: v2.verify_certificate_v2(c12))

    # NC13: JSON float literal injection
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf1:
        tf1.write('{"claimed_lb": [78227, 125000], "bad_float": 0.625816}\n')
        p13 = tf1.name
    try:
        expect_reject("NC13_json_float_injection", lambda: v1.load_strict_json(p13), lambda: v2.read_exact_json(p13))
    finally:
        os.unlink(p13)

    # NC14: JSON NaN / Infinity constant injection
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf2:
        tf2.write('{"claimed_lb": [78227, 125000], "bad_const": NaN}\n')
        p14 = tf2.name
    try:
        expect_reject("NC14_json_nan_constant_injection", lambda: v1.load_strict_json(p14), lambda: v2.read_exact_json(p14))
    finally:
        os.unlink(p14)

    print("\nALL 14/14 HOSTILE NEGATIVE CONTROLS REJECTED BY BOTH V1 AND V2 + GENUINE POSITIVE CONTROL PASSED!")


if __name__ == "__main__":
    main()
