import mpmath as mp
import pytest
import sympy as s

from hypra import NativeConfig, expand_epsilon
from hypra.errors import UnsupportedExpressionError
from hypra.symbolic import reduce_known_hpl

eps, r = s.symbols("eps r", real=True)
domain = s.And(r > 0, r < 1)
family = s.appellf1(-eps, eps, 1, 1 - eps, -1, r)
uncached = NativeConfig(use_cache=False)


def test_scalar_equation_from_euler_integrand():
    # For eps < 0 the Euler density is integrable and the primitive vanishes
    # at zero. Its value at one supplies the inhomogeneous boundary term.
    t = s.symbols("t", positive=True)
    density = -eps * t ** (-eps - 1) * (1 + t) ** (-eps)
    kernel = 1 / (1 - r * t)
    primitive = -eps * t ** (-eps) * (1 + t) ** (1 - eps) * kernel
    lhs = (1 + r) * s.diff(kernel, r) - eps * (kernel + 2 * (kernel - 1) / r)
    assert s.factor(s.diff(primitive, t) / density - lhs) == 0
    assert primitive.subs(t, 1) == -eps * 2 ** (1 - eps) / (1 - r)


def test_appell_double_pole_and_independent_interior_quadrature():
    result = expand_epsilon(family / eps**2, eps, through=0, assumptions=domain, config=uncached)
    assert result.provenance["plan"]["internal_order"] == 2
    assert result.coefficient(-2) == 1
    assert result.coefficient(-1) == s.log(1 - r)
    quadratic = result.coefficient(0)
    assert quadratic.series(r, 0, 1).removeO() == s.pi**2 / 12
    with mp.workdps(55):
        for rational in (s.Rational(1, 5), s.Rational(3, 5)):
            x = mp.mpf(int(rational.p)) / int(rational.q)
            reference = -mp.polylog(2, x) + mp.quad(
                lambda t, x=x: mp.log1p(t) / (t * (1 - x * t)), [0, 1]
            )
            actual = mp.mpf(str(quadratic.subs(r, rational).evalf(50)))
            assert abs(actual - reference) < mp.mpf("1e-40")


def test_appell_higher_orders_match_scalar_recurrence_and_boundary():
    permuted = s.appellf1(-eps, eps, 1, 1 - eps, -1, r, evaluate=False)
    result = expand_epsilon(1 + permuted, eps, 4, domain, config=uncached)
    boundary = expand_epsilon(s.hyper([-eps, eps], [1 - eps], -1), eps, 4, config=uncached)
    previous = result.coefficient(0) - 1
    assert previous == 1
    for n in range(1, 5):
        coefficient = result.coefficient(n)
        g = boundary.coefficient(n - 1)
        two = (-s.log(2)) ** (n - 1) / s.factorial(n - 1)
        rhs = previous + 2 * (previous - g) / r - 2 * two / (1 - r)
        residual = reduce_known_hpl((1 + r) * coefficient.diff(r) - rhs)
        # Derivatives of the two dilogarithms introduce Li_1(±r).
        aliases = {s.polylog(1, x): -s.log(1 - x) for x in (r, -r)}
        assert s.cancel(residual.xreplace(aliases)) == 0
        assert s.expand(coefficient.series(r, 0, 1).removeO() - boundary.coefficient(n)) == 0
        previous = coefficient


def test_appell_zero_and_fail_closed_scopes():
    gauss = s.hyper([-eps, eps], [1 - eps], -1)
    assert (
        expand_epsilon(family.subs(r, 0), eps, 2).polynomial
        == expand_epsilon(gauss, eps, 2).polynomial
    )
    with pytest.raises(UnsupportedExpressionError, match="0 < r < 1"):
        expand_epsilon(family, eps, 1)
    with pytest.raises(UnsupportedExpressionError, match="Supported Appell family"):
        expand_epsilon(s.appellf1(-eps, eps, 2, 1 - eps, -1, r), eps, 1, domain)
    with pytest.raises(UnsupportedExpressionError, match="Appell internal order 5"):
        expand_epsilon(family / eps**5, eps, 0, domain)
