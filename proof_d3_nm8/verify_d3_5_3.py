#!/usr/bin/env python3
"""
Exact end-to-end symbolic verification of the OQP #40 strong algebraic lower bound
for d = 3, (n, m) = (5, 3) (and by A <-> B symmetry, (3, 5)):

    p_{5,3}(A, B) >= Tr((A^(5/3) B)^3)

Verifies all rational square-root lower-bound cross-multiplication identities,
strict positivity of denominators on the punctured quadrant (s, t >= 0, s + t > 0),
and the final zero-negative-coefficient ZZ[s, t] certificate polynomial directly
from the raw kernel definition K_{5,3}, with zero external certificate files.
"""

import itertools
import time
import sympy as sp


s, t = sp.symbols("s t")
x, y = 1 + s, 1 + t


def ZP(expr):
    return sp.Poly(sp.expand(expr), s, t, domain="ZZ")


def K53_num(a, b, c):
    h5 = sum(
        p * q * r * u * v
        for p, q, r, u, v in itertools.combinations_with_replacement([a**3, b**3, c**3], 5)
    )
    return ZP(h5 - 21 * (a * b * c) ** 5)


def assert_nonneg(name, poly):
    assert not poly.is_zero, f"{name} is identically zero!"
    neg = [c for c in poly.coeffs() if c < 0]
    assert len(neg) == 0, f"{name} contains {len(neg)} negative coefficients!"


def assert_pos_on_punched_quadrant(name, P):
    """Verify P(s,t) in ZZ_{>=0}[s,t] is strictly positive for s,t >= 0, s+t > 0."""
    assert_nonneg(name, P)
    has_const = any(m == (0, 0) and c > 0 for m, c in P.terms())
    has_pure_s = any(m[0] > 0 and m[1] == 0 and c > 0 for m, c in P.terms())
    has_pure_t = any(m[0] == 0 and m[1] > 0 and c > 0 for m, c in P.terms())
    assert has_const or (has_pure_s and has_pure_t), f"{name} may vanish on axes!"


def main() -> None:
    t0 = time.time()

    X, Y, S, T = ZP(x), ZP(y), ZP(s), ZP(t)
    N112, N221 = K53_num(1, 1, x), K53_num(x, x, 1)
    N223, N332 = K53_num(1, 1, y), K53_num(y, y, 1)
    N113, N331 = K53_num(1, 1, x * y), K53_num(x * y, x * y, 1)
    N123 = K53_num(1, x, x * y)

    Q112, r1 = N112.div(S**2)
    assert r1.is_zero
    Q221, r2 = N221.div(S**2)
    assert r2.is_zero
    Q332, r3 = N332.div(T**2)
    assert r3.is_zero

    # Homogeneity check
    assert K53_num(x, x, x * y) == (X**15) * N223
    assert K53_num(x * y, x * y, x) == (X**15) * N332
    print(f"[PASS 1/4] Kernel definitions and homogeneity verified ({time.time() - t0:.2f}s)")

    # Cross-multiplication identities for rational sqrt bounds D_A, D_B, D_C
    gA = ZP((x**6 + 13) * (2 * y**6 + 13))
    Den_A = Q112 * Q332 + X * (gA**2)
    Num_DA = ZP(2) * S * T * Q112 * Q332 * gA
    A_num, A_den = N112 * N332, X**5 * Y**10
    GA_num, GA_den = S * T * gA, X**2 * Y**5
    assert Num_DA * (A_num * GA_den**2 + GA_num**2 * A_den) == (
        X**2 * Y**5 * Den_A
    ) * (ZP(2) * A_num * GA_num * GA_den)

    Den_B = N331 + (S**2) * Q221 * (Y**14)
    Num_DB = ZP(2) * (S**2) * Q221 * N331 * (Y**2)
    B_num, B_den = N221 * N331, X**20 * Y**10
    GB_num, GB_den = N221 * (Y**2), X**10
    assert Num_DB * (B_num * GB_den**2 + GB_num**2 * B_den) == (
        X**10 * Den_B
    ) * (ZP(2) * B_num * GB_num * GB_den)

    C_scaled = (X**15) * N223 * N113
    Den_C = N123**2 + C_scaled
    Num_KminusDC = N123 * (N123**2 - C_scaled)
    C_num, C_den = N223 * N113, X**5 * Y**10
    GC_num, GC_den = N123, X**10 * Y**5
    assert Num_KminusDC * GC_den * (GC_num**2 * C_den + C_num * GC_den**2) == (
        X**10 * Y**5 * Den_C
    ) * GC_num * (GC_num**2 * C_den - C_num * GC_den**2)
    print(f"[PASS 2/4] Rational sqrt identities D_A, D_B, D_C verified ({time.time() - t0:.2f}s)")

    # Strict positivity of denominators on s, t >= 0, s + t > 0
    assert_pos_on_punched_quadrant("Den_A", Den_A)
    assert_pos_on_punched_quadrant("Den_B", Den_B)
    assert_pos_on_punched_quadrant("Den_C", Den_C)
    print(f"[PASS 3/4] Strict denominator positivity verified ({time.time() - t0:.2f}s)")

    # Final certificate: D_A + D_B - (K123 - D_C) >= 0
    Main_53 = (
        (X**8) * Num_DA * Den_B * Den_C
        + (Y**5) * Num_DB * Den_A * Den_C
        - Num_KminusDC * Den_A * Den_B
    )
    assert_nonneg("Main_53", Main_53)
    print(
        f"[PASS 4/4] Main (5,3) certificate verified "
        f"(deg={Main_53.total_degree()}, terms={len(Main_53.terms())}, zero negative coeffs) "
        f"({time.time() - t0:.2f}s)"
    )

    print(f"\n[ALL PASSED] d=3, (5,3) & (3,5) full exact symbolic proof verified in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
