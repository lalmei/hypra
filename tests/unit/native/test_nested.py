"""Independent checks of Bargieła (14)–(17) and the Laurent planner."""

import mpmath as mp
import pytest
import sympy as s

from hypra import IncompleteExpansionError, UnsupportedExpressionError, decode_expr, encode_expr
from hypra.native.nested import kampe_de_feriet, srivastava

eps, z = s.symbols("eps z")
Q = s.Rational


def _box_s(e, x):
    return srivastava(
        (2, 2 + e),
        (3 + 2 * e, 3 + 2 * e),
        (1, 2 + 2 * e, 2 + 2 * e),
        (2, 2 + e),
        (1, 1 + e, 1 + 2 * e),
        (2 + e, 2 + 2 * e),
        x,
    )


def test_k_inhomogeneous_gauss_equation():
    # Eq. (15), checked against the pFq source by its rising factorials.
    e = Q(-1, 13)
    a, alpha = (1, 1 + e), (2 + 2 * e, 1 - e)
    b, beta = (1 + 2 * e, 1 + 2 * e, -e), (2 + 2 * e, 1 + e)
    p = kampe_de_feriet(a, alpha, b, beta, z).taylor(14)
    u, v = (x - 1 for x in alpha)
    for n in range(15):
        lhs = (n + u) * (n + v) * p.coeff(z, n)
        if n:
            lhs -= s.prod(n - 1 + x for x in a) * p.coeff(z, n - 1)
        rhs = (
            u
            * v
            * s.prod(s.rf(x, n) for x in (*a, *b))
            / (s.factorial(n) * s.prod(s.rf(x, n) for x in (u, v, *beta)))
        )
        assert lhs == rhs


@pytest.mark.parametrize("e", [Q(-1, 17), Q(0), Q(1, 11)])
def test_s_specific_recursion_17(e):
    polynomial = _box_s(e, z).taylor(12)
    prev = inner = s.S.Zero
    for n in range(13):
        inner += 1 / ((n + 1 + e) * (n + 1 + 2 * e))
        current = polynomial.coeff(z, n)
        assert (n + 2 + 2 * e) ** 2 * current == (
            (n + 1) * (n + 1 + e) * prev + 4 * (1 + e) ** 3 * (1 + 2 * e) * inner
        )
        prev = current


def test_freeze_inner_and_finite_outer_sum():
    # The inner cumulative sum 1 - 2 + 1 vanishes from n=2 onwards.
    f = kampe_de_feriet((-4, 1), (2, -5), (-2,), (), z)
    assert f.terminating() == f.taylor(6) == 1 - Q(2, 5) * z
    assert f.expand(eps, 0) == f.terminating()
    # A singular lower parameter beyond the last evaluated term is harmless.
    g = kampe_de_feriet((-1, 1), (-1, 1), (1,), (), z)
    assert g.terminating() == 1 + 2 * z
    assert kampe_de_feriet((1, 1), (1, 1), (1,), (), 0).terminating() == 1


def test_several_pole_levels_and_exact_transport():
    f = srivastava((-3, 1), (eps, 1), (1, 1), (eps - 1,), (1, eps), (2 * eps,), z)
    # Three lower hits at two different steps, one cancelled by an upper.
    raw = sum(
        s.rf(-3, n)
        / s.rf(eps, n)
        * z**n
        * sum(
            s.factorial(r)
            / s.rf(eps - 1, r)
            * sum(s.rf(eps, m) / s.rf(2 * eps, m) for m in range(r + 1))
            for r in range(n + 1)
        )
        for n in range(4)
    )
    assert s.cancel(f.terminating() - raw) == 0
    prefactor = (1 - eps) / eps
    expected = s.series(raw * prefactor, eps, 0, 2).removeO()
    actual = f.expand(eps, 1, prefactor=prefactor)
    assert (actual - expected).expand() == 0
    assert decode_expr(encode_expr(actual)) == actual
    assert f.expand(eps, -4, prefactor=prefactor) == 0
    assert f.expand(eps, -3, prefactor=prefactor) == expected.coeff(eps, -3) / eps**3


@pytest.mark.parametrize("x", [Q(-1, 4), Q(1, 3), Q(3, 5)])
def test_k_high_weight_laurent_from_binomial_primitive(x):
    # Hockey stick identity: sum_{r<=n} (eps)_r/r! = (1+eps)_n/n!.
    # Division by n+1 integrates (1-x)^(-1-eps) from zero.
    f = kampe_de_feriet((1, 1), (1, 2), (eps,), (), x)
    result = f.laurent(eps, 6, prefactor=1 / eps, dps=43)
    assert result.tail_bound < 10**-45
    assert result.stability_gap < 10**-45
    for k in range(-1, 7):
        expected = (-s.log(1 - x)) ** (k + 2) / (x * s.factorial(k + 2))
        assert abs(result.value.coeff(eps, k) - expected.evalf(55)) < 10**-43


@pytest.mark.parametrize("side", [-1, 1])
def test_gauss_limit_near_pole_and_simple_residue(side):
    x, delta = Q(1, 3), Q(side, 10**10)

    def gauss(c):
        return kampe_de_feriet((1, 1), (1, c), (0,), (), x)

    fixed = gauss(-1 + delta).evaluate(dps=40)
    with mp.workdps(65):
        expected = mp.hyp2f1(1, 1, mp.mpf(-1 + delta), mp.mpf(x))
        assert abs(mp.mpf(str(fixed.value)) - expected) < mp.mpf("1e-36")
    residue = gauss(eps).laurent(eps, -1, dps=40).value.coeff(eps, -1)
    assert abs(residue - x / (1 - x) ** 2) < 10**-40


def test_tiny_upper_shift_is_not_a_termination():
    # Rounding both parameters to -1 first would truncate this geometric series.
    a = -1 + Q(1, 10**150)
    f = kampe_de_feriet((a, 1), (a, 1), (0,), (), Q(1, 2))
    assert abs(f.evaluate(dps=40).value - 2) < 10**-40


def test_explicit_limits_and_rejections():
    f = _box_s(eps, z)
    with pytest.raises(UnsupportedExpressionError, match="Nonterminating"):
        f.expand(eps, 2)
    with pytest.raises(UnsupportedExpressionError, match="counts"):
        kampe_de_feriet((1, 1), (1, 1), (1, 1), (), z)
    with pytest.raises(UnsupportedExpressionError, match="Fixed singular"):
        kampe_de_feriet((1, 1), (1, -1), (1,), (), z).taylor(3)
    with pytest.raises(UnsupportedExpressionError, match="affine"):
        _box_s(eps**2, z).expand(eps, 0, degree=2)
    with pytest.raises(UnsupportedExpressionError, match="independent"):
        _box_s(eps, eps).expand(eps, 0, degree=2)
    with pytest.raises(UnsupportedExpressionError, match="rational prefactor"):
        f.expand(eps, 0, degree=1, prefactor=s.gamma(eps))
    with pytest.raises(UnsupportedExpressionError, match="exact"):
        _box_s(0.0, z)
    with pytest.raises(UnsupportedExpressionError, match="exact"):
        kampe_de_feriet(("1", 1), (1, 1), (1,), (), z)
    with pytest.raises(UnsupportedExpressionError, match="rational"):
        _box_s(0, 1).evaluate()
    with pytest.raises(ValueError, match="degree"):
        f.taylor(513)
    with pytest.raises(ValueError, match="internal order"):
        f.expand(eps, 32, degree=1, prefactor=1 / eps)
    with pytest.raises(IncompleteExpansionError, match="tail"):
        _box_s(0, Q(99, 100)).evaluate(max_terms=8)


def test_s_first_correction_from_differentiated_recursion():
    # The explicit eps**3 prefactor in (18) means S_1 contributes to finite I.
    with mp.workdps(65):
        harmonic2 = harmonic3 = prev = derivative = mp.mpf(0)
        coefficients = []
        for n in range(360):
            k = mp.mpf(n + 1)
            harmonic2 += k**-2
            harmonic3 += k**-3
            current = (k**2 * prev + 4 * harmonic2) / (k + 1) ** 2
            derivative = (
                k**2 * derivative
                + k * prev
                + 20 * harmonic2
                - 12 * harmonic3
                - 4 * (k + 1) * current
            ) / (k + 1) ** 2
            coefficients.append(derivative)
            prev = current
        for x in (Q(1, 3), Q(1, 2), Q(2, 3)):
            expected = mp.polyval(coefficients[::-1], mp.mpf(x))
            value = _box_s(eps, x).laurent(eps, 1, dps=45).value
            assert abs(mp.mpf(str(value.coeff(eps, 1))) - expected) < mp.mpf("1e-45")
