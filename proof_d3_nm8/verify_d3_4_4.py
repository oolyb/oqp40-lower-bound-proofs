#!/usr/bin/env python3
"""
Exact end-to-end symbolic verification of the OQP #40 strong algebraic lower bound
for d = 3, (n, m) = (4, 4):

    p_{4,4}(A, B) >= Tr((A B)^4)

All inequalities are verified directly from the raw symmetric kernel definition
K_{4,4}(a, b, c, d) = h_4(a, b, c, d) / (a*b*c*d) - 35 in exact ZZ[s, t] arithmetic
(with ordered eigenvalues a_1 = 1, a_2 = 1 + s, a_3 = (1 + s)(1 + t), s, t >= 0),
requiring zero external certificate files and zero floating-point approximations.
"""

import itertools
import time
from math import lcm
import sympy as sp


s, t = sp.symbols("s t")
x, y = 1 + s, 1 + t


def ZP(expr):
    return expr if isinstance(expr, sp.Poly) else sp.Poly(sp.expand(expr), s, t, domain="ZZ")


class RF:
    """Exact ZZ[s, t] rational function with small-step cross-cancellation."""

    def __init__(self, n, d=1, reduce=True):
        self.n, self.d = ZP(n), ZP(d)
        if self.n.is_zero:
            self.d = ZP(1)
            return
        if reduce and not self.d.is_one:
            g = sp.gcd(self.n, self.d)
            if not g.is_one:
                self.n, self.d = self.n.exquo(g), self.d.exquo(g)
        if self.d.LC() < 0:
            self.n, self.d = -self.n, -self.d

    def _comb(self, o, add=True, reduce=True):
        if self.d == o.d:
            num = self.n + o.n if add else self.n - o.n
            return RF(num, self.d, reduce=reduce)
        c1, pp1 = self.d.primitive()
        c2, pp2 = o.d.primitive()
        if pp1 == pp2:
            L = lcm(int(c1), int(c2))
            a, b = self.n * (L // int(c1)), o.n * (L // int(c2))
            return RF(a + b if add else a - b, pp1 * L, reduce=reduce)
        g = sp.gcd(self.d, o.d)
        d1, d2 = self.d.exquo(g), o.d.exquo(g)
        a, b = self.n * d2, o.n * d1
        return RF(a + b if add else a - b, self.d * d2, reduce=reduce)

    def __add__(self, o):
        return self._comb(o, True, True)

    def __sub__(self, o):
        return self._comb(o, False, True)

    def mul(self, o, reduce=True):
        if self.n.is_zero or o.n.is_zero:
            return RF(0)
        if not reduce:
            return RF(self.n * o.n, self.d * o.d, reduce=False)
        g1 = sp.gcd(self.n, o.d)
        g2 = sp.gcd(o.n, self.d)
        return RF(
            self.n.exquo(g1) * o.n.exquo(g2),
            self.d.exquo(g2) * o.d.exquo(g1),
            reduce=False,
        )

    def __mul__(self, o):
        return self.mul(o, True)

    def __truediv__(self, o):
        return self.mul(RF(o.d, o.n, reduce=False), True)

    def sq(self, reduce=True):
        return RF(self.n * self.n, self.d * self.d, reduce=reduce)


def K_rf(a, b, c, d):
    h4 = sum(
        p * q * r * u
        for p, q, r, u in itertools.combinations_with_replacement([a, b, c, d], 4)
    )
    return RF(h4 - 35 * a * b * c * d, a * b * c * d)


def assert_nonneg(name, poly):
    assert not poly.is_zero, f"{name} is identically zero!"
    neg = [c for c in poly.coeffs() if c < 0]
    assert len(neg) == 0, f"{name} contains {len(neg)} negative coefficients!"


def main() -> None:
    t0 = time.time()

    a1, a2, a3 = sp.Integer(1), x, x * y
    B1, B2, B3 = K_rf(a3, a3, a1, a2), K_rf(a1, a1, a2, a3), K_rf(a2, a2, a1, a3)
    K1112, K1122, K2221 = K_rf(a1, a1, a1, a2), K_rf(a1, a1, a2, a2), K_rf(a2, a2, a2, a1)
    K2223, K2233, K3332 = K_rf(a2, a2, a2, a3), K_rf(a2, a2, a3, a3), K_rf(a3, a3, a3, a2)
    K1113, K3331, K3311 = K_rf(a1, a1, a1, a3), K_rf(a3, a3, a3, a1), K_rf(a3, a3, a1, a1)

    assert_nonneg("B3_num", B3.n)
    assert_nonneg("B3_den", B3.d)

    # Step 1: Tangent discriminants
    for nm, expr in [
        ("tangent1", RF(4) * K1112 * K2221 - K1122.sq()),
        ("tangent2", RF(4) * K2223 * K3332 - K2233.sq()),
    ]:
        assert_nonneg(nm + "_num", expr.n)
        assert_nonneg(nm + "_den", expr.d)
    print(f"[PASS 1/5] Tangent discriminants verified ({time.time() - t0:.2f}s)")

    # Step 2: Rational square-root lower bounds D1 <= sqrt(U1), D2 <= sqrt(U2)
    sG1 = K2221 + RF(s * t * ((26 * x + 5) * y + 42), 3 * x * y)
    U1 = B1 * K2221
    D1 = (RF(2) * U1 * sG1) / (U1 + sG1.sq())

    tG2 = K2223 + RF(s * t * (x * (4 * y**3 + 12 * y**2 + 17 * y + 8) + 56), 4 * x * y)
    U2 = B2 * K2223
    D2 = (RF(2) * U2 * tG2) / (U2 + tG2.sq())

    assert ((U1 - D1.sq()) - U1 * (U1 - sG1.sq()).sq() / (U1 + sG1.sq()).sq()).n.is_zero
    assert ((U2 - D2.sq()) - U2 * (U2 - tG2.sq()).sq() / (U2 + tG2.sq()).sq()).n.is_zero
    print(f"[PASS 2/5] Rational sqrt lower-bound identities D1, D2 verified ({time.time() - t0:.2f}s)")

    # Step 3: Certificate I3: D1 + D2 - B3 >= 0
    I3 = (D1 + D2) - B3
    assert_nonneg("I3_num", I3.n)
    assert_nonneg("I3_den", I3.d)
    print(f"[PASS 3/5] Certificate I3 (zero negative coeffs) verified ({time.time() - t0:.2f}s)")

    # Step 4: Certificates I4a (P >= 0) and I4b (R >= 0)
    c11 = (K1122 / (RF(2) * K2221)) * D1
    c23 = (K2233 / (RF(2) * K2223)) * D2
    alpha3 = B1 - c23
    beta3 = B2 - c11

    P_rf = (B3 * K3331)._comb(alpha3.sq(False), add=False, reduce=False)
    Q_rf = (B3 * K3311)._comb((RF(2) * alpha3 * beta3), add=False, reduce=False)
    R_rf = (B3 * K1113)._comb(beta3.sq(False), add=False, reduce=False)

    assert_nonneg("I4a(P)_num", P_rf.n)
    assert_nonneg("I4a(P)_den", P_rf.d)
    assert_nonneg("I4b(R)_num", R_rf.n)
    assert_nonneg("I4b(R)_den", R_rf.d)
    print(f"[PASS 4/5] Certificates I4a, I4b (zero negative coeffs) verified ({time.time() - t0:.2f}s)")

    # Step 5: Certificate I5: (4*P*R - Q^2) / B3 >= 0
    PR4 = P_rf.mul(R_rf, reduce=False)
    PR4 = RF(PR4.n * 4, PR4.d, reduce=False)
    Q2 = Q_rf.sq(reduce=False)
    Disc = PR4._comb(Q2, add=False, reduce=False)

    q_poly, r_poly = Disc.n.set_domain("QQ").div(B3.n.set_domain("QQ"))
    assert r_poly.is_zero, "Disc is not divisible by B3!"
    assert_nonneg("I5(Disc/B3)_num", q_poly)
    assert_nonneg("I5(Disc/B3)_den", Disc.d)
    print(f"[PASS 5/5] Certificate I5 (zero negative coeffs) verified ({time.time() - t0:.2f}s)")

    print(f"\n[ALL PASSED] d=3, (4,4) full exact symbolic proof verified in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
