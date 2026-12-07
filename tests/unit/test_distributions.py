import pytest
import sympy as s

from hypra import (
    EndpointDelta,
    PlusDistribution,
    expand_endpoint_distribution,
    mellin_moment,
)
from hypra.errors import UnsupportedExpressionError
from hypra.serialization import decode_expr, encode_expr

z, eps = s.symbols("z eps")
kernel = (1 - z) ** (-1 - 2 * eps)


def beta_integer(n, eta):
    return s.factorial(n - 1) / s.prod(eta + j for j in range(n))


def test_distribution_coefficients_and_ast():
    out = expand_endpoint_distribution((1 + z**2) * kernel, z, eps, through=1)
    assert out.coefficient(-1) == -EndpointDelta(z)
    assert out.coefficient(0) == 2 * PlusDistribution(0, z) - (1 + z)
    expected = -4 * PlusDistribution(1, z) + 2 * (1 + z) * s.log(1 - z)
    assert s.expand(out.coefficient(1) - expected) == 0
    assert decode_expr(out.to_dict()["polynomial"]) == out.polynomial
    assert r"\right]_{+}" in out.latex() and r"\delta" in out.latex()


@pytest.mark.parametrize("n", [1, 2, 3, 5])
def test_composed_moment_matches_beta(n):
    # The finite factorial product needs neither harmonic sums nor a Mellin transform.
    out = expand_endpoint_distribution((1 + z**2) * kernel, z, eps, through=2)
    moment = mellin_moment(out, z, n)
    beta = beta_integer(n, -2 * eps) + beta_integer(n + 2, -2 * eps)
    assert moment.through == 2 and moment.epsilon == eps
    assert (moment.polynomial - beta.apart(eps).series(eps, 0, 3).removeO()).expand() == 0
    if n == 1:
        assert [moment.coefficient(i) for i in (-1, 0, 1)] == [-1, -s.S(3) / 2, -s.S(7) / 2]


def test_symbolic_mellin_index():
    N = s.symbols("N", integer=True, positive=True)
    assert mellin_moment(PlusDistribution(0, z), z, N) == -s.harmonic(N - 1)
    assert mellin_moment(z**3 * EndpointDelta(z), z, N) == 1
    out = expand_endpoint_distribution((1 + z**2) * kernel, z, eps, through=2)
    symbolic = mellin_moment(out, z, N)
    assert decode_expr(encode_expr(symbolic.polynomial)) == symbolic.polynomial
    for n in (1, 3):
        assert symbolic.polynomial.subs(N, n).expand() == mellin_moment(out, z, n).polynomial


def test_cancelled_endpoint_and_linearity():
    regular = (1 - z) ** (-2 * eps)
    expected = 1 - 2 * eps * s.log(1 - z)
    for expr in ((1 - z) * kernel, regular):
        assert expand_endpoint_distribution(expr, z, eps, through=1).polynomial == expected
    c = s.Symbol("c")
    other = (1 - z) ** (eps / 3 - 1)
    out = expand_endpoint_distribution(c * (regular + other), z, eps, through=0)
    assert out.polynomial == c + c * PlusDistribution(0, z) + 3 * c * EndpointDelta(z) / eps
    assert expand_endpoint_distribution(regular, z, eps, through=-1).polynomial == 0
    assert expand_endpoint_distribution(other, z, eps, through=-2).polynomial == 0


@pytest.mark.parametrize(
    "expr",
    [
        kernel / (1 + z),
        eps * kernel,
        (1 - z) ** (eps**2 - 1),
        (1 - z) ** (-2 + eps),
        (1 - z) ** (s.sqrt(2) * eps - 1),
        eps,
        s.Float("0.5") * kernel,
    ],
)
def test_reject_invalid_threshold(expr):
    with pytest.raises(UnsupportedExpressionError):
        expand_endpoint_distribution(expr, z, eps, through=1)


@pytest.mark.parametrize("n", [0, -2, True, s.S.Half, s.Symbol("N"), z])
def test_reject_invalid_mellin_index(n):
    with pytest.raises(UnsupportedExpressionError):
        mellin_moment(PlusDistribution(1, z), z, n)


def test_reject_products_of_distributions_and_excess_depth():
    with pytest.raises(UnsupportedExpressionError, match="linear distributions"):
        mellin_moment(PlusDistribution(1, z) ** 2, z, 1)
    with pytest.raises(UnsupportedExpressionError, match="limit"):
        expand_endpoint_distribution(kernel, z, eps, through=13)


def test_mismatched_variable_and_unsupported_weights():
    x = s.Symbol("x")
    regular = expand_endpoint_distribution((1 - z) ** eps, z, eps, through=0)
    with pytest.raises(UnsupportedExpressionError, match="variable"):
        mellin_moment(regular, x, 3)
    with pytest.raises(UnsupportedExpressionError, match="polynomial"):
        mellin_moment(PlusDistribution(1, z) / (1 + z), z, 2)
    for invalid in (EndpointDelta(x) * kernel, kernel / (1 - z)):
        with pytest.raises(UnsupportedExpressionError):
            expand_endpoint_distribution(invalid, z, eps, through=1)
