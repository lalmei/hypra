"""Independent numerical references for the eight normalized double-box masters.

Bargieła, arXiv:2612.37797v1, Eqs. (2), (9), (10), and Salvatori,
arXiv:2612.47112v1, PlanarN4SYM/lower_loop/B2.m (powers -4 through +1).
The latter coefficients are specialized to S=x, T=1 and regrouped by hand.
Rotating the ladder exchanges s,t. Seven propagator signs cancel the sign
in (2), so f7 = eps**4 B2(x, 1) at -s=1, with the same measure per loop.
No ancillary program is needed for the comparison.
"""

from functools import cache

import mpmath as mp
import pytest
import sympy as s

from hypra.double_box import double_box
from hypra.hpl.numeric import hpl_evalf
from hypra.symbolic import HPL


def _ladder(x):
    """Independent strict harmonic sums for G, including one extra order for f8."""
    # Each positive index k encodes k-1 zero letters followed by -1.
    # G_{a,b,...} = (-1)^depth sum_{n>m>...>0} (-x)^n / (n^a m^b ...).
    # At |x| <= 0.67 even bounding each inner sum by n gives a tail
    # below 1e-61 after 450 terms, including one x derivative here.
    last = 450

    @cache
    def harmonic(*indices):
        if not indices:
            return [mp.mpf(1)] * (last + 1)
        previous = harmonic(*indices[1:])
        values = [mp.mpf(0)]
        for n in range(1, last + 1):
            values.append(values[-1] + previous[n - 1] / n ** indices[0])
        return values

    powers = [(-x) ** n for n in range(1, last + 1)]

    @cache
    def g(a, *tail):
        inner = harmonic(*tail)
        return (-1) ** (1 + len(tail)) * mp.fsum(
            p * inner[n - 1] / n**a for n, p in enumerate(powers, 1)
        )

    y, u, v = mp.log(x), mp.zeta(2), mp.zeta(3)
    a = -2 * y**2 - 12 * u
    b = 8 * y**3 / 3 + 20 * y * u - 4 * v
    return (
        4,
        -5 * y,
        2 * y**2 - 15 * u,
        (2 * y**3 - 65 * v) / 3 + 33 * y * u + a * g(1) + 4 * y * g(2) - 4 * g(3),
        -4 * y**4 / 3
        - 36 * y**2 * u
        + 88 * y * v / 3
        - 174 * u**2 / 5
        + b * g(1)
        + a * g(1, 1)
        + (2 * y**2 + 40 * u) * g(2)
        + 4 * y * (g(1, 2) + g(2, 1) - 6 * g(3))
        - 4 * (g(1, 3) + g(2, 2) + g(3, 1))
        + 44 * g(4),
        14 * y**5 / 15
        + 26 * y**3 * u
        - 46 * y**2 * v / 3
        + 633 * y * u**2 / 10
        + 73 * u * v
        - 383 * mp.zeta(5) / 5
        - (2 * y**4 + 26 * y**2 * u + 28 * y * v + 34 * u**2) * g(1)
        + b * g(1, 1)
        + a * g(1, 1, 1)
        + 4 * y * (g(1, 1, 2) + g(1, 2, 1) + g(2, 1, 1))
        - 4 * (g(1, 1, 3) + g(1, 2, 2) + g(1, 3, 1) + g(2, 1, 2) + g(2, 2, 1) + g(3, 1, 1))
        + (4 * y**2 + 52 * u) * g(1, 2)
        - 32 * y * g(1, 3)
        + 56 * g(1, 4)
        + (-16 * y**3 / 3 - 72 * y * u + 72 * v) * g(2)
        + (14 * y**2 + 112 * u) * g(2, 1)
        - 52 * y * g(2, 2)
        + 76 * g(2, 3)
        + (24 * y**2 + 4 * u) * g(3)
        - 72 * y * g(3, 1)
        + 96 * g(3, 2)
        + 116 * g(4, 1)
        - 112 * g(5),
    )


def _lower(x, e):
    """Evaluate Eq. (10) at nonzero complex regulator without expanding any factor."""

    def gamma(n):
        return mp.gamma(1 + n * e)

    c = mp.exp(2 * mp.euler * e) * gamma(-1) ** 3 * gamma(2) / gamma(-3)
    z, w = x / (1 + x), 1 / (1 + x)
    r, t = x ** (-2 * e), (1 + x) ** e
    p = gamma(1) * gamma(-2) / gamma(-1)
    q = gamma(1) * gamma(-1) * gamma(2) * gamma(-2) / (gamma(3) * gamma(-3))
    return (
        c * r,
        c,
        -c * p / 4,
        -c * gamma(1) ** 2 * gamma(-1) * gamma(-3) / (gamma(2) * gamma(-2) ** 2),
        c
        * (
            -3 * e * p * z * mp.hyp2f1(1, 1 + e, 2 + 2 * e, z) / (4 * (1 + 2 * e))
            - 3 * e * r * w * mp.hyp2f1(1, 1 + e, 2 + e, w) / (2 * (1 + e))
            + 9 * q * r * t / 4
        ),
        c
        * (
            (mp.hyp2f1(1, 2 * e, 1 + 2 * e, z) + r * mp.hyp2f1(1, 2 * e, 1 + 2 * e, w)) / 4
            - mp.pi * e * mp.cot(2 * mp.pi * e) * r * t**2
        ),
    )


def _reference(x):
    # Cauchy coefficients at 32 equally spaced nodes on |epsilon|=1/200.
    nodes = [root / 200 for root in mp.unitroots(32)]
    values = [_lower(x, e) for e in nodes]
    # Complex-step differentiation keeps the real-valued ladder and its
    # derivative independent of Hypra's HPL differentiation and evaluation.
    h = mp.mpf("1e-32")
    ladder = _ladder(x + mp.j * h)
    for k in range(5):
        lower = [
            mp.re(mp.fsum(row[i] / e**k for row, e in zip(values, nodes)) / len(nodes))
            for i in range(6)
        ]
        f1, f2, f3, f4, f5, f6 = lower
        f7, derivative = mp.re(ladder[k]), mp.im(ladder[k + 1]) / h
        f8 = (
            (1 + x) * derivative / 2
            + (f7 + 3 * (f1 + f2) / 2 - 2 * f5 - 6 * f6) / x
            - 3 * f2 / 2
            - 3 * f3
            - f4
        )
        yield (*lower, f7, f8)


@pytest.mark.parametrize("point", [s.Rational(1, 5), s.Rational(2, 5), s.Rational(2, 3)])
def test_all_master_coefficients(point):
    x, eps = s.Symbol("x", positive=True), s.Symbol("eps")
    solution = double_box(x, eps, order=4)
    with mp.workdps(80):
        z = mp.mpf(int(point.p)) / int(point.q)
        words = set().union(*(expr.atoms(HPL) for expr in solution))
        replacements = {h: s.Float(str(hpl_evalf(h.word, point, dps=60)), 60) for h in words}
        numeric = [expr.xreplace(replacements).subs(x, point).expand() for expr in solution]
        for power, reference in enumerate(_reference(z)):
            for row, (expr, expected) in enumerate(zip(numeric, reference, strict=True), 1):
                actual = mp.mpf(str(expr.coeff(eps, power).evalf(55)))
                assert abs(actual - expected) < mp.mpf("1e-45"), (row, power, actual, expected)
