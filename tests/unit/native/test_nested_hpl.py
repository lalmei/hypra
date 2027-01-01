"""The complete infinite sums must have the defining series, including poles."""

import pytest
import sympy as s

from hypra import (
    HPL,
    UnsupportedExpressionError,
    decode_expr,
    expand_nested_hpl,
    hpl_series,
    kampe_de_feriet,
)
from hypra.double_box_numeric import _kernels

e, z = s.symbols("e z")


@pytest.mark.parametrize("index", range(6))
def test_box_hpl_resummation(index):
    # In f7, S carries e^3, every K at least one e.
    depth = 1 if index == 3 else 3
    kernel = _kernels(e, z, z)[index]
    result = expand_nested_hpl(kernel, e, depth)
    assert decode_expr(result.to_dict()["polynomial"]) == result.polynomial
    assert s.expand(hpl_series(result.polynomial, z, 9) - kernel.expand(e, depth, degree=8)) == 0
    numeric = _kernels(e, s.S.Half, s.S.Half)[index].laurent(e, depth, dps=40)
    for k in range(depth + 1):
        exact = result.coefficient(k).subs(z, s.S.Half).evalf(47)
        assert abs(exact - numeric.value.coeff(e, k)) < 10**-38


def test_parameter_and_external_poles_survive_resummation():
    f = kampe_de_feriet((1, 1), (1, e), (0,), (), z)
    r = expand_nested_hpl(f, e, 0, prefactor=1 / e)
    assert r.provenance["internal_order"] == 2
    assert s.cancel(r.coefficient(-2) - z / (1 - z) ** 2) == 0
    assert s.expand(hpl_series(r.polynomial, z, 9) - f.expand(e, 0, degree=8, prefactor=1 / e)) == 0
    assert s.cancel(expand_nested_hpl(f, e, 0, prefactor=e).coefficient(0) - z / (1 - z) ** 2) == 0


def test_shuffle_binomial_closed_form_and_guards():
    f = kampe_de_feriet((1, 1), (1, 2), (e,), (), z)
    r = expand_nested_hpl(f, e, 4)
    for k in range(5):
        assert r.coefficient(k) == HPL((1,) * (k + 1), z) / z
    with pytest.raises(UnsupportedExpressionError, match="budget"):
        expand_nested_hpl(f, e, 8, prefactor=1 / e)
    for argument in (-1, 0, 1, 2, s.Symbol("z", negative=True)):
        with pytest.raises(UnsupportedExpressionError, match="interior"):
            expand_nested_hpl(kampe_de_feriet((1, 1), (1, 2), (e,), (), argument), e, 1)
    for a in (-1 + e, s.S.Half + e, 5 + e):
        with pytest.raises(UnsupportedExpressionError, match="budget"):
            expand_nested_hpl(kampe_de_feriet((1, a), (1, 2), (e,), (), z), e, 1)
    with pytest.raises(UnsupportedExpressionError, match="finite sum"):
        expand_nested_hpl(kampe_de_feriet((1, 0), (1, 0), (e,), (), z), e, 1)
