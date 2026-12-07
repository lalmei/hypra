"""Exact endpoint distributions on [0, 1] and their Mellin moments."""

from typing import cast, overload

import sympy as s

from .api import ExpansionResult
from .errors import UnsupportedExpressionError
from .serialization import encode_expr
from .symbolic import EndpointDelta, PlusDistribution

_MAX_LOG_POWER = 12


def _polynomial(expression, z):
    try:
        return s.Poly(expression, z)
    except s.PolynomialError as exc:
        raise UnsupportedExpressionError(f"Expected an exact polynomial in {z}") from exc


def _exact_expression(value):
    if type(value) is int:
        value = s.Integer(value)
    if not isinstance(value, s.Expr):
        raise TypeError("Expected an exact SymPy expression")
    if value.has(s.Float, s.nan, s.oo, -s.oo, s.zoo):
        raise UnsupportedExpressionError("Input must be exact and finite")
    return value


def expand_endpoint_distribution(
    expr: s.Expr, z: s.Symbol, eps: s.Symbol, *, through: int
) -> ExpansionResult:
    """Expand polynomial-weighted (1-z)**(-1+a*eps) on [0, 1].

    The nonzero slope a must be rational. The plus prescription subtracts the
    endpoint value of the test function. The inclusive order may be at most 12.
    """
    if not isinstance(z, s.Symbol) or not isinstance(eps, s.Symbol) or eps == z:
        raise TypeError("z and eps must be distinct SymPy symbols")
    if type(through) is not int:
        raise TypeError("through must be an integer inclusive Laurent order")
    if through > _MAX_LOG_POWER:
        raise UnsupportedExpressionError(f"Threshold order exceeds limit {_MAX_LOG_POWER}")
    expr = _exact_expression(expr)
    if expr.has(EndpointDelta, PlusDistribution):
        raise UnsupportedExpressionError("Threshold numerators must be ordinary polynomials")
    input_ast = encode_expr(expr)
    base = 1 - z
    polynomial = s.S.Zero
    for term in s.Add.make_args(s.expand_mul(expr)):
        if term == 0:
            continue
        weight, singular = term.as_independent(eps, as_Add=False)
        if not isinstance(singular, s.Pow) or singular.base != base:
            raise UnsupportedExpressionError("Expected a power of 1-z with rational epsilon slope")
        exponent = _polynomial(singular.exp, eps)
        shift, slope = exponent.nth(0), exponent.nth(1)
        if exponent.degree() != 1 or not isinstance(slope, s.Rational):
            raise UnsupportedExpressionError("Endpoint exponent must have a nonzero rational slope")
        if not isinstance(shift, s.Integer) or shift < -1:
            raise UnsupportedExpressionError("Endpoint exponent must have integer part >= -1")
        # SymPy may already have cancelled factors of 1-z against the pole.
        numerator = _polynomial(weight * base ** (shift + 1), z)
        endpoint = numerator.eval(1)
        regular = (numerator - endpoint).exquo(s.Poly(base, z)).as_expr()
        eta = slope * eps
        if through >= -1:
            polynomial += endpoint * EndpointDelta(z) / eta
        for k in range(through + 1):
            coefficient = endpoint * PlusDistribution(k, z) + regular * s.log(base) ** k
            polynomial += eta**k * coefficient / s.factorial(k)
    return ExpansionResult(
        s.expand(polynomial),
        eps,
        through,
        {
            "operation": "expand_endpoint_distribution",
            "input": input_ast,
            "variable": encode_expr(z),
            "interval": [0, 1],
        },
    )


def _beta_coefficient(index, order):
    """[eta**order] product_{j=1}^index (1 + eta/j)**(-1)."""
    # The logarithmic derivative has coefficients (-1)**p * H_index^(p)
    # at power p-1. This recurrence also holds for symbolic positive moments.
    coefficients: list[s.Expr] = [s.S.One]
    for k in range(1, order + 1):
        coefficients.append(
            s.Add(
                *[(-1) ** p * s.harmonic(index, p) * coefficients[k - p] for p in range(1, k + 1)]
            )
            / k
        )
    return coefficients[-1]


def _moment_expression(expr, z, N):
    result = s.S.Zero
    logarithm = s.log(1 - z)
    for term in s.Add.make_args(s.expand_mul(expr)):
        nodes = term.atoms(EndpointDelta, PlusDistribution)
        if nodes:
            if len(nodes) != 1:
                raise UnsupportedExpressionError("Mellin moments require linear distributions")
            node = next(iter(nodes))
            if node.args[-1] != z:
                raise UnsupportedExpressionError(
                    "Distribution variable differs from Mellin variable"
                )
            weight = term / node
            if weight.has(EndpointDelta, PlusDistribution):
                raise UnsupportedExpressionError("Mellin moments require linear distributions")
            if isinstance(node, EndpointDelta):
                result += _polynomial(weight, z).eval(1)
                continue
            k = int(cast(s.Integer, node.args[0]))
        else:
            power = term.as_powers_dict().get(logarithm, s.S.Zero)
            if not isinstance(power, s.Integer) or power < 0:
                raise UnsupportedExpressionError("Logarithm power must be a nonnegative integer")
            k = int(power)
            weight = term / logarithm**k
        if k > _MAX_LOG_POWER:
            raise UnsupportedExpressionError(f"Mellin log power exceeds limit {_MAX_LOG_POWER}")
        for (degree,), scalar in _polynomial(weight, z).terms():
            M = N + degree
            if nodes:
                # k! [eta**(k+1)] eta B(M,eta) after subtracting the pole.
                moment = s.factorial(k) * _beta_coefficient(M - 1, k + 1)
            else:
                # k! [eta**k] B(M,1+eta).
                moment = s.factorial(k) * _beta_coefficient(M, k) / M
            result += scalar * moment
    return result


@overload
def mellin_moment(
    distribution: ExpansionResult, z: s.Symbol, N: s.Expr | int
) -> ExpansionResult: ...


@overload
def mellin_moment(distribution: s.Expr | int, z: s.Symbol, N: s.Expr | int) -> s.Expr: ...


def mellin_moment(
    distribution: ExpansionResult | s.Expr | int, z: s.Symbol, N: s.Expr | int
) -> ExpansionResult | s.Expr:
    """Pair with z**(N-1) for a positive integer N or a symbol with those assumptions.

    Transform an ExpansionResult coefficient by coefficient, preserving its
    certified order, or transform a single distribution coefficient directly.
    """
    if not isinstance(z, s.Symbol):
        raise TypeError("z must be a SymPy symbol")
    if type(N) is int:
        N = s.Integer(N)
    if not isinstance(N, (s.Integer, s.Symbol)) or not (N.is_integer and N.is_positive):
        raise UnsupportedExpressionError("N must be a positive integer or positive integer symbol")
    if N == z:
        raise UnsupportedExpressionError(
            "Mellin index must be independent of the endpoint variable"
        )
    if isinstance(distribution, ExpansionResult):
        source = distribution.provenance
        if source.get("operation") == "expand_endpoint_distribution" and source.get(
            "variable"
        ) != encode_expr(z):
            raise UnsupportedExpressionError("Distribution variable differs from Mellin variable")
        if distribution.epsilon in (z, N):
            raise UnsupportedExpressionError(
                "Mellin variable and index must be independent of epsilon"
            )
        expr = distribution.polynomial
    else:
        expr = distribution
    expr = _exact_expression(expr)
    input_ast = encode_expr(expr)
    result = _moment_expression(expr, z, N)
    if isinstance(distribution, ExpansionResult):
        return ExpansionResult(
            result,
            distribution.epsilon,
            distribution.through,
            {
                "operation": "mellin_moment",
                "input": input_ast,
                "variable": encode_expr(z),
                "index": encode_expr(N),
                "source": distribution.provenance,
            },
        )
    return result
