"""Exact resummation of integer-base coincident K and S Laurent jets."""

from functools import lru_cache
from typing import cast

import sympy as s

from ..api import ExpansionResult
from ..errors import UnsupportedExpressionError
from ..hpl.algebra import inverse_theta_plus, shuffle_expand
from ..serialization import encode_expr
from .nested import NestedHypergeometric

_M = s.Dummy("m")
_Z = s.Dummy("z", positive=True)


@lru_cache(maxsize=1024)
def _apply(multiplier, expression, z):
    """Apply a rational multiplier in m to [z^m] expression, m >= 0."""
    if not expression or not multiplier:
        return s.S.Zero
    parts = []
    for term in s.Add.make_args(s.apart(multiplier, _M)):
        coeff, factor = term.as_independent(_M, as_Add=False)
        base, power = factor.as_base_exp()
        value = expression
        if power < 0:
            shift = base - _M
            if not isinstance(shift, s.Integer):
                raise UnsupportedExpressionError("Unexpected non-integral Euler shift")
            for _ in range(-int(power)):
                value = inverse_theta_plus(value, z, shift)
        elif factor != 1:
            if base != _M:
                raise UnsupportedExpressionError("Unexpected Euler multiplier")
            for _ in range(int(power)):
                value = shuffle_expand(z * value.diff(z), z)
        parts.append(coeff * value)
    return shuffle_expand(s.Add(*parts), z)


def _weight(row):
    # At epsilon=0, (1+a)_m / (1+d)_m is rational in m.
    def rising(a):
        return s.prod((_M + i) / i for i in range(1, int(a) + 1))

    return s.cancel(s.prod(rising(a) / rising(d) for a, _, d, _ in row))


def _ratio(factors, order):
    # R(m+1,e)/R(m+1,0), expanded by multiplication and formal division.
    terms = [s.S.One] + [s.S.Zero] * order
    for a, b, d, t in factors:
        for k in range(order, 0, -1):
            terms[k] += terms[k - 1] * b / (_M + 1 + a)
        for k in range(1, order + 1):
            terms[k] = s.cancel(terms[k] - terms[k - 1] * t / (_M + 1 + d))
    return terms


def expand_nested_hpl(
    kernel: NestedHypergeometric, epsilon: s.Symbol, through: int, *, prefactor: s.Expr | int = 1
) -> ExpansionResult:
    """Expand an infinite K or S in HPLs on 0 < z < 1 (inclusive Laurent order).

    A symbolic argument denotes this interval. Rational affine parameters have
    integer bases 0..4. At most ten pairs including factorials, twelve total
    units of base shift, and internal regulator order eight. A rational
    prefactor in epsilon is expanded together with the nested function.
    """
    if not isinstance(kernel, NestedHypergeometric):
        raise TypeError("Expected a coincident K or S")
    argument = kernel.z
    if not (
        isinstance(argument, s.Symbol)
        and argument.is_integer is not True
        and argument.is_positive is not False
        and (1 - argument).is_positive is not False
        or argument.is_Rational
        and 0 < argument < 1
    ):
        raise UnsupportedExpressionError("Expected a symbol on 0 < z < 1 or an interior rational")
    rows, poles, plan, initial = kernel._plan(epsilon, through, prefactor)
    factors = [pair for row in rows for pair in row]
    if any(d == 0 and t == 0 for _, _, d, t in factors):
        raise UnsupportedExpressionError(
            "Use the finite sum for a fixed singular lower after termination"
        )
    order = plan.internal_order
    if (
        order > 8
        or len(factors) > 10
        or any(not x.is_Integer or not 0 <= x <= 4 for a, _, d, _ in factors for x in (a, d))
        or sum(abs(a - d) for a, _, d, _ in factors) > 12
    ):
        raise UnsupportedExpressionError(
            "Nested HPL base, rank, shift or internal order exceeds budget"
        )
    z = _Z
    # Strip n=0. For n=m+1 normalize each state by the product of
    # epsilon=0 ratios from index 1 to m, so its leading recurrence is
    # just a partial sum. All moving poles are confined to the first step.
    source = [s.S.Zero] * (order + 1)
    scaled = sum(v * epsilon**k for k, v in enumerate(initial)) * epsilon**poles
    for row in reversed(rows):
        first = s.cancel(
            scaled * s.prod((a + b * epsilon) / (d + t * epsilon) for a, b, d, t in factors)
        )
        first = first.series(epsilon, 0, order + 1).removeO().expand()
        ratio = _ratio(factors, order)
        state = []
        for k in range(order + 1):
            correction = s.Add(*(_apply(ratio[j], state[k - j], z) for j in range(1, k + 1)))
            state.append(
                shuffle_expand((first.coeff(epsilon, k) + source[k] + z * correction) / (1 - z), z)
            )
        weight = _weight(row)
        source = [_apply(weight, value, z) for value in state]
        del factors[-len(row) :]
    polynomial = s.Add(
        *(
            epsilon ** (k - plan.pole_bound)
            * shuffle_expand(scaled.expand().coeff(epsilon, k) + z * source[k], z)
            for k in range(through + plan.pole_bound + 1)
        )
    ).xreplace({z: argument})
    return ExpansionResult(
        cast(s.Expr, polynomial),
        epsilon,
        through,
        {
            "method": "nested-hpl",
            "domain": "0<z<1",
            "internal_order": order,
            "levels": [
                [[encode_expr(p) for p in params] for params in pair] for pair in kernel.levels
            ],
            "argument": encode_expr(argument),
            "prefactor": encode_expr(prefactor),
        },
    )
