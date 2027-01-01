"""Exact checks of the differential system, normalization and origin limit."""

import json

import pytest
import sympy as s

from hypra import (
    HPL,
    MZV,
    UnsupportedExpressionError,
    decode_expr,
    double_box_integral,
    evaluate_double_box,
    hpl_series,
)
from hypra.cli import main
from hypra.double_box import A, B, double_box

x, scale = s.symbols("x S", positive=True)
e = s.Symbol("eps")


def test_all_rows_and_scalar_inhomogeneity():
    f = double_box(x, e)
    for k in range(1, 5):
        v = s.Matrix([component.coeff(e, k) for component in f])
        previous = s.Matrix([component.coeff(e, k - 1) for component in f])
        residual = v.diff(x) - (A / x + B / (1 + x)) * previous
        assert residual.applyfunc(s.cancel) == s.zeros(8, 1)

    # Bargieła (5),(8), independently of matrix ordering.
    def theta(v):
        return x * v.diff(x)

    scalar = (1 + x) * theta(theta(f[6])) + (e - 1) * theta(f[6]) - 2 * e * (1 + e) * f[6]
    source = e * (1 + 3 * e) * (3 * f[0] + 3 * f[1] - 4 * f[4] - 12 * f[5]) - 4 * e**2 * x * f[3]
    residual = (scalar - source).expand()
    for k in range(5):
        assert s.cancel(residual.coeff(e, k)) == 0


def test_regge_log_polynomial_and_weight_eight():
    f = double_box(x, e, 8)
    y, u, v = s.log(x), s.zeta(2), s.zeta(3)
    # Leading power of rotated B2 at fixed -s=1 after dropping vanishing G words.
    expected = [
        4,
        -5 * y,
        2 * y**2 - 15 * u,
        2 * y**3 / 3 + 33 * y * u - 65 * v / 3,
        -4 * y**4 / 3 - 36 * y**2 * u + 88 * y * v / 3 - 174 * u**2 / 5,
    ]
    for k, value in enumerate(expected):
        assert s.expand(hpl_series(f[6].coeff(e, k), x, 1) - value) == 0
    assert f[6].coeff(e, 8).coeff(MZV((5, 3))) == -144
    assert f[7].coeff(e, 8).coeff(MZV((5, 3))) == 48


def test_measure_pole_budget_signs_and_scaling():
    leading = [
        (2, 1 / x),
        (2, 1),
        (3, -s.S.One / 4),
        (2, 1),
        (3, -9 / (4 * x)),
        (2, (s.pi**2 / 2 + HPL((0, 0), x)) / (1 + x)),
        (4, 4 / x),
        (4, s.Rational(9, 4)),
    ]
    for i, ((pole, value), dimension) in enumerate(
        zip(leading, [1, 1, 1, 2, 2, 1, 3, 2], strict=True), 1
    ):
        r = double_box_integral(i, x, e, scale=scale)
        assert r.coefficient(-pole - 1) == 0
        assert s.cancel(scale**dimension * r.coefficient(-pole) - value) == 0
        assert (
            s.cancel(
                scale * r.coefficient(0).diff(scale)
                + dimension * r.coefficient(0)
                + 2 * r.coefficient(-1)
            )
            == 0
        )
    assert double_box_integral(7, x, e, through=-5).polynomial == 0


@pytest.mark.parametrize("delta", [s.Rational(1, 10**6), s.Rational(-1, 10**6)])
def test_finite_regulator_eq18_both_sides(delta):
    # All six nested functions and their shifted versions contribute.
    for point in (s.Rational(1, 5), s.Rational(2, 5), s.Rational(2, 3)):
        full = evaluate_double_box(point, delta, dps=33)
        for value, series in zip(full, double_box(point, e), strict=True):
            assert abs(value - series.subs(e, delta).evalf(42)) < 500 * abs(delta) ** 5


def test_cli_and_rejections(capsys):
    assert main(["double-box", "7", "--x", "2/5", "--through", "0"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["provenance"]["internal_order"] == 4
    assert decode_expr(data["polynomial"]) == double_box_integral(7, s.Rational(2, 5), e).polynomial
    for invalid in ("0", "-1", "1/0", "0.5", "sin(1)"):
        assert main(["double-box", "7", "--x", invalid]) == 2
        assert json.loads(capsys.readouterr().err)["status"] == "error"
    for value in (-1, 0, e, x * e, 0.5, s.I, s.Symbol("unknown")):
        with pytest.raises(UnsupportedExpressionError):
            double_box(value, e)
    for master, through in [(0, 0), (9, 0), (7, 5), (1, 7)]:
        with pytest.raises(ValueError):
            double_box_integral(master, x, e, through=through)
    for point, delta in [(1, s.S.Zero), (1, s.S.Half), (33, s.Rational(1, 5))]:
        with pytest.raises(UnsupportedExpressionError):
            evaluate_double_box(point, delta)


@pytest.mark.parametrize("side", ["upper", "lower"])
def test_large_x_matches_smirnov_28(side):
    # Smirnov hep-ph/9905323 (28): f7 = -eps^4 K. At positive x, neither
    # side of the auxiliary HPL inversion may introduce an imaginary part.
    from hypra import analytic_continue_hpl

    y = s.Symbol("y", positive=True)
    f = double_box(x, e)[6]
    transformed = f.xreplace(
        {
            h: analytic_continue_hpl(h.word, x, region="x>1", boundary=side).subs(x, 1 / y)
            for h in f.atoms(HPL)
        }
    )
    l = s.log(y)
    expected = (
        4
        + 5 * e * l
        + e**2 * (2 * l**2 - 5 * s.pi**2 / 2)
        - e**3 * (7 * s.pi**2 * l / 2 + 65 * s.zeta(3) / 3)
        + e**4 * (83 * s.pi**4 / 90 - s.pi**2 * l**2 / 3 - 76 * s.zeta(3) * l / 3)
    )
    assert s.expand(hpl_series(transformed, y, 1) - expected) == 0
