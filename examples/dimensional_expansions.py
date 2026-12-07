"""Run with uv run python examples/dimensional_expansions.py."""

import sympy as s

from hypra import (
    expand_epsilon,
    reduce_hpl_to_known_functions,
    solve_canonical_system,
)


def main():
    eps, r = s.symbols("eps r", real=True)

    # A double pole needs the first three Taylor coefficients, including order zero.
    gauss = expand_epsilon(s.hyper([-eps, eps], [1 - eps], -1), eps, through=2)
    two = (2 ** (-eps)).series(eps, 0, 3)
    residues = {
        0: s.Matrix([[2, -2, 0], [0, 0, 0], [0, 0, 0]]),
        1: s.Matrix([[0, 0, -1], [0, 0, 0], [0, 0, 0]]),
        -1: s.Matrix([[-1, 2, -1], [0, 0, 0], [0, 0, 0]]),
    }
    first, _, _ = solve_canonical_system(residues, [gauss, gauss, two], r, eps, through=2)
    family = s.appellf1(-eps, eps, 1, 1 - eps, -1, r)
    direct = expand_epsilon(family / eps**2, eps, through=0, assumptions=(r > 0) & (r < 1))
    for n in range(3):
        difference = first.coefficient(n) - direct.coefficient(n - 2)
        assert reduce_hpl_to_known_functions(difference.expand(), r, domain="0<z<1").expand() == 0
    print("Appell expansion with a double pole:", direct.expression)


if __name__ == "__main__":
    main()
