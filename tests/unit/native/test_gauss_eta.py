import sympy as s

from hypra import HPL, decode_expr, encode_expr, expand_epsilon


def test_negative_gauss_boundary_exact_cubic_round_trip():
    eps = s.Symbol("eps")
    result = expand_epsilon(s.hyper([-eps, eps], [1 - eps], -1), eps, through=3)
    assert decode_expr(encode_expr(result.polynomial)) == result.polynomial
    assert [result.coefficient(k) for k in range(3)] == [1, 0, s.pi**2 / 12]
    half_value = s.zeta(3) / 8 - s.log(2) ** 3 / 6
    cubic = result.coefficient(3).subs(HPL((0, 1, 1), s.S.Half), half_value)
    assert cubic == 5 * s.zeta(3) / 8
