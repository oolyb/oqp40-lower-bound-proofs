"""Exact symbolic verification of the cyclic kernel identity for Theorem 1
(OQP #40 lower bound for (n, m) = (3, 3) in arbitrary dimension d >= 1).

Verifies:
    G(x, y; z) + G(y, z; x) + G(z, x; y) === K_{3,3}(x, y, z)
using pure symbolic arithmetic in SymPy (zero floating-point approximation).
"""

import itertools
import sympy as sp


def main() -> None:
    x, y, z = sp.symbols("x y z", positive=True)

    # Complete homogeneous symmetric polynomial h_3(x, y, z) (10 terms)
    h3 = sum(
        a * b * c
        for a, b, c in itertools.combinations_with_replacement((x, y, z), 3)
    )
    K33 = sp.simplify(h3 / (x * y * z) - 10)

    # Explicit PSD kernel G(x, y; z) = scaled Cauchy kernel + rank-1 kernel
    cauchy_part = (
        8
        / (z * (x + y))
        * (x * (x - z) / (x + z))
        * (y * (y - z) / (y + z))
    )
    rank1_part = (
        ((x - z) * (3 * x + z) / (x * (x + z)))
        * ((y - z) * (3 * y + z) / (y * (y + z)))
    )
    G = cauchy_part + rank1_part

    # 1. Verify boundary conditions: G(x, z; z) = 0 and G(x, x; z) = K_{3,3}(x, x, z)
    assert sp.simplify(G.subs(y, z)) == 0, "Boundary condition G(x, z; z) = 0 failed"
    assert (
        sp.simplify(G.subs(y, x) - K33.subs(y, x)) == 0
    ), "Diagonal condition G(x, x; z) = K_{3,3}(x, x, z) failed"

    # 2. Verify exact cyclic identity: G(x, y; z) + G(y, z; x) + G(z, x; y) === K_{3,3}(x, y, z)
    cyc_sum = (
        G
        + G.subs({x: y, y: z, z: x}, simultaneous=True)
        + G.subs({x: z, y: x, z: y}, simultaneous=True)
    )
    diff = sp.simplify(cyc_sum - K33)
    assert diff == 0, f"Cyclic identity failed with residual: {diff}"

    print(
        "[PASS] Exact symbolic identity "
        "G(x,y;z) + G(y,z;x) + G(z,x;y) === K_{3,3}(x,y,z) verified!"
    )


if __name__ == "__main__":
    main()