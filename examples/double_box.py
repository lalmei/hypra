"""Compute the double box at s=-1, t=-2/5, including the finite part."""

import sympy as s

from hypra import double_box_integral, evaluate_double_box, expand_nested_hpl, kampe_de_feriet
from hypra.double_box import double_box


def main():
    eps, z = s.symbols("eps z")
    x = s.Rational(2, 5)
    integral = double_box_integral(7, x, eps)
    for k in range(-4, 1):
        print(f"I7 [eps^{k}] = {integral.coefficient(k).evalf(24)}")

    # First K in (18), expanded as a function of z=x/(1+x).
    kernel = kampe_de_feriet(
        (1, 1 + eps), (2 + 2 * eps, 1 - eps), (1 + 2 * eps, -eps), (1 + eps,), z
    )
    print("K through first order", expand_nested_hpl(kernel, eps, 1).expression)

    # Independently sum the full finite-regulator answer, including S.
    delta = s.Rational(-1, 10**6)
    exact = evaluate_double_box(x, delta, dps=32)
    series = double_box(x, eps)
    for index, (full, polynomial) in enumerate(zip(exact, series, strict=True), 1):
        residual = full - polynomial.subs(eps, delta).evalf(40)
        print(f"f{index} full minus fourth-order approximation = {residual.evalf(4)}")


if __name__ == "__main__":
    main()
