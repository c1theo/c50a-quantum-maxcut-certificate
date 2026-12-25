#!/usr/bin/env python3
"""Strict OP-16 AST Zero-Float / Zero-Div / Zero-Assert / Zero-NonStdlib Auditor.

Audits every verifier script in c50a_record to guarantee:
  1. Zero float or complex literals anywhere in the AST.
  2. Zero ast.Div ('/') operators anywhere in the AST (must use Fraction(a, b) or //).
  3. Zero ast.Assert statements anywhere in the AST (must raise explicit exceptions under -O).
  4. Zero calls to float(), complex(), eval(), exec(), compile(), __import__().
  5. Zero imports of floating-point or third-party modules (math, cmath, decimal,
     statistics, random, numpy, scipy, mpmath, sympy, flint, etc.).
  6. Mandatory strict JSON parse_float AND parse_constant rejection inside json.load/loads.
"""

import ast
import os
import sys

BANNED_MODULES = {
    "math", "cmath", "decimal", "statistics", "random", "array", "struct",
    "numpy", "scipy", "mpmath", "sympy", "flint", "gmpy2", "torch", "jax",
    "pandas", "cvxpy", "pulp", "ortools", "highspy",
}

BANNED_CALLS = {
    "float", "complex", "eval", "exec", "compile", "__import__", "round",
}


def audit_file(path):
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=path)
    violations = []
    json_calls = 0
    json_strict_calls = 0

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"L{node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append("ast.Div ('/') operator forbidden")
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            violations.append(f"L{node.lineno}: '/' division operator forbidden (use Fraction or //)")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            violations.append(f"L{node.lineno}: '/=' division operator forbidden")
        elif isinstance(node, ast.Assert):
            violations.append(f"L{node.lineno}: ast.Assert forbidden (stripped by python -O)")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in BANNED_MODULES:
                    violations.append(f"L{node.lineno}: banned import '{alias.name}'")
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in BANNED_MODULES:
                    violations.append(f"L{node.lineno}: banned from-import '{node.module}'")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALLS:
                violations.append(f"L{node.lineno}: banned call '{node.func.id}()'")
            elif isinstance(node.func, ast.Attribute) and node.func.attr in ("load", "loads"):
                if isinstance(node.func.value, ast.Name) and node.func.value.id == "json":
                    json_calls += 1
                    kw_names = {kw.arg for kw in node.keywords}
                    if "parse_float" in kw_names and "parse_constant" in kw_names:
                        json_strict_calls += 1
                    else:
                        violations.append(
                            f"L{node.lineno}: json.{node.func.attr}() missing parse_float and/or parse_constant guard"
                        )

    if json_calls == 0:
        violations.append("no strict json.load/loads call found")
    elif json_strict_calls != json_calls:
        violations.append(f"only {json_strict_calls}/{json_calls} json calls enforce strict float/constant rejection")

    # Deduplicate generic ast.Div message if line-numbered BinOp already caught it
    if any("division operator forbidden" in v for v in violations):
        violations = [v for v in violations if v != "ast.Div ('/') operator forbidden"]

    return violations, json_strict_calls


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    targets = sys.argv[1:] if len(sys.argv) > 1 else [
        os.path.join(base_dir, "verify_c50a_v1.py"),
        os.path.join(base_dir, "verify_c50a_v2.py"),
    ]
    any_fail = False
    for path in targets:
        if not os.path.isfile(path):
            print(f"[AST FAIL] File not found: {path}")
            any_fail = True
            continue
        violations, n_json = audit_file(path)
        if violations:
            any_fail = True
            print(f"[AST FAIL] {os.path.basename(path)}: {len(violations)} violations")
            for v in violations:
                print(f"   - {v}")
        else:
            print(f"[AST PASS] {os.path.basename(path)}: 0 float/complex literals, 0 '/', 0 assert, 0 banned imports/calls, {n_json} strict JSON guard(s)")
    if any_fail:
        sys.exit(1)
    print("AST AUDIT SUMMARY: ALL VERIFIERS PASSED WITH 0 VIOLATIONS.")


if __name__ == "__main__":
    main()
