"""Exact projections of Salvatori, arXiv:2612.47112v1, PlanarN4SYM.zip (CC BY 4.0).

G equals H for letters 0 and -1. The ladder integral files keep trailing zeros.
The amplitude files have already moved them into explicit scale logarithms.
"""

import json
from fractions import Fraction
from pathlib import Path

import pytest
import sympy as s

from hypra import HPL, MZV, decode_expr, encode_expr, expand_epsilon, hpl_series, reduce_mzv
from hypra.native.planning import laurent_coefficient

Q = s.Rational
e, x, X, Y = s.symbols("eps x X Y")
z2, z3, z5, z7 = map(s.zeta, (2, 3, 5, 7))
z53 = MZV((5, 3))


@pytest.mark.parametrize(
    "loops,log,c7,c6,c0,d7,d6,d0,m",
    [
        # four_loop/a.m, T/S, powers -1 and 0
        (4, Y, -Q(10, 9), Q(40, 9), -Q(4096, 2835), Q(40, 9), -Q(80, 9), Q(2048, 2835), 275),
        # five_loop/I1.m, S/T, powers -3 and -2
        (
            5,
            X,
            -Q(35, 144),
            Q(175, 144),
            -Q(625, 567),
            Q(175, 144),
            -Q(875, 288),
            Q(3125, 4536),
            Q(21694, 75),
        ),
    ],
)
def test_scale_recurrence(loops, log, c7, c6, c0, d7, d6, d0, m):
    # Select the indicated words, zeta(3) dressing and pure highest scale power.
    # D leaves the ratio x fixed. Test the two published powers independently.
    word7 = HPL((-1,) * 5 + (0, 0), x) + z3 * HPL((-1,) * 4, x)
    word6 = HPL((-1,) * 4 + (0, 0), x)
    word8 = HPL((-1,) * 6 + (0, 0), x)
    low = c7 * word7 + c6 * log * word6 + c0 * log**7
    high = c7 * word8 + m * z53 + d7 * log * word7 + d6 * log**2 * word6 + d0 * log**8
    p = 8 - 2 * loops
    projected = decode_expr(encode_expr(e**p * high + e ** (p - 1) * low))
    top = laurent_coefficient(projected, e, p)
    previous = laurent_coefficient(projected, e, p - 1)
    assert s.expand(previous + (top.diff(X) + top.diff(Y)) / loops) == 0
    assert top.coeff(z53) == m and reduce_mzv(z53) == z53
    # Six integrations over 1/(1+x) of log^2(x)/2 at small x.
    assert hpl_series(word8, x, 7).expand().coeff(s.log(x), 2) == x**6 / (2 * s.factorial(6))


def test_projected_cusp_from_log_amplitude():
    # Project to the tangential constant at x=S/T=0, T=1. In this alphabet
    # products shuffle, so nonempty words cannot contribute to the constant.
    basis = [
        (1,),
        (),
        (z2,),
        (z3,),
        (z2**2,),
        (z2 * z3, z5),
        (z2**3, z3**2),
        (z2**2 * z3, z2 * z5, z7),
        (z2**4, z2 * z3**2, z3 * z5, z53),
    ]
    data = json.loads((Path(__file__).parents[1] / "fixtures/salvatori.json").read_text())
    amplitudes, logarithms = {}, {}
    for loop, rows in enumerate(data["amplitudes"], 1):
        amplitudes[loop] = sum(
            e ** (w - 2 * loop)
            * sum(Q(Fraction(q)) * term for q, term in zip(row, monomials, strict=True))
            for w, (row, monomials) in enumerate(zip(rows, basis, strict=True))
        )
        # a dM/da = M a d(log M)/da. Retain weights 0..8 after each product.
        log_term = amplitudes[loop] - sum(
            Q(k, loop) * logarithms[k] * amplitudes[loop - k] for k in range(1, loop)
        )
        logarithms[loop] = sum(
            e**p * laurent_coefficient(log_term, e, p) for p in range(-2 * loop, 9 - 2 * loop)
        )
    assert amplitudes[5].coeff(e, -2).coeff(z53) == Q(3352, 45)
    assert all(laurent_coefficient(logarithms[5], e, p) == 0 for p in range(-10, -2))
    cusp = -50 * laurent_coefficient(logarithms[5], e, -2)
    assert not cusp.has(z53)
    # Independent gammaK5.m, with a=2g^2.
    assert cusp == Q(14192, 175) * z2**4 + 8 * z2 * z3**2 + 40 * z3 * z5


def test_evanescent_multiplier_retains_finite_term():
    # Xu's local cancellation motivates retaining evanescent multipliers.
    result = expand_epsilon((4 - (4 - 2 * e)) * s.gamma(e), e, through=0)
    assert result.coefficient(0) == 2
