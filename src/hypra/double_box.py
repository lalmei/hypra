"""Massless planar ladder on the positive real x=t/s axis, d=4-2 epsilon.

Henn (arXiv:1304.1806), canonical system, with the propagator numbering
and normalization of Bargieła (arXiv:2612.37797), Eqs. (1), (2), (7), (10).
"""

from functools import cache
from itertools import product

import sympy as s

from .api import ExpansionResult
from .canonical_system import canonical_coefficients
from .errors import UnsupportedExpressionError
from .hpl.regularization import shuffle_regularized_hpl_at_one
from .native.planning import plan_expansion
from .serialization import encode_expr

# d f = epsilon (A d log x + B d log(1+x)) f.
A = (
    s.ImmutableMatrix(
        [
            [-4, 0, 0, 0, 0, 0, 0, 0],
            *([[0] * 8] * 3),
            [3, 0, 0, 0, -4, 0, 0, 0],
            [-1, 1, 0, 0, 0, -4, 0, 0],
            [-6, -6, 0, 0, 8, 24, -4, 0],
            [9, 6, -6, -2, -8, -36, 2, 2],
        ]
    )
    / 2
)
B = (
    s.ImmutableMatrix(
        [
            *([[0] * 8] * 4),
            [-3, 0, 6, 0, 2, 0, 0, 0],
            [0, 0, 0, 0, 0, 4, 0, 0],
            [6, 12, 12, 4, -8, -24, 4, 4],
            [-9, -6, 6, -2, 8, 36, -2, -2],
        ]
    )
    / 2
)

# Three independent rows of B. Reality on x>0 and absence of a u cut
# give two real conditions per row. The remaining anchors are f2 and f4.
_ROWS = B[4:7, :]
_ANCHORS = s.eye(8)[[1, 3], :]
_INVERSE = _ANCHORS.col_join(_ROWS).col_join(_ROWS * A).inv()


@cache
def _connection(n):
    """Tangential transport 0 -> 1 after x=-y, without the origin phase."""
    result = s.zeros(8)
    for word in product((0, 1), repeat=n):
        constant = shuffle_regularized_hpl_at_one(word)
        if constant != 0:
            result += constant * s.prod((A if i == 0 else -B for i in word), start=s.eye(8))
    return result.applyfunc(s.expand).as_immutable()


@cache
def _constraints(n):
    # Right multiplication by exp(i*pi*epsilon*A) rotates the origin tangent.
    # Even powers give the real part, odd powers the imaginary part / (pi*epsilon).
    real, imag = s.zeros(8), s.zeros(8)
    for j in range(0, n + 1, 2):
        term = _connection(n - j) * A**j * (-(s.pi**2)) ** (j // 2) / s.factorial(j)
        real += term
        imag += term * A / (j + 1)
    return (_ROWS * real).col_join(_ROWS * imag).applyfunc(s.expand)


@cache
def _anchors(n):
    """Logarithmic derivative recurrence for c and the signed f4 Gamma quotient."""
    if n == 0:
        return s.ImmutableMatrix([1, -1])
    result = s.zeros(2, 1)
    for k in range(2, n + 1):
        weights = s.diag(3 + (-2) ** k - 3**k, 4 + 2 * (-1) ** k - 2 * 2**k)
        result += s.zeta(k) * weights * _anchors(n - k)
    return (result / n).applyfunc(s.expand).as_immutable()


@cache
def _boundary(n):
    rhs = s.zeros(6, 1)
    for k in range(1, n + 1):
        rhs -= _constraints(k) * _boundary(n - k)
    return (_INVERSE * _anchors(n).col_join(rhs)).applyfunc(s.expand).as_immutable()


def _positive_argument(value, epsilon):
    if type(value) is int:
        value = s.Integer(value)
    if (
        not isinstance(value, s.Expr)
        or value.has(epsilon, s.Float)
        or (value.is_positive is not True or value.is_finite is not True)
    ):
        raise UnsupportedExpressionError(
            "Expected an exact positive finite regulator-independent argument"
        )
    encode_expr(value)
    return value


def double_box(x: s.Expr | int, epsilon: s.Symbol, order: int = 4) -> tuple[s.Expr, ...]:
    """Return the eight canonical f_i as exact polynomials through order 0..8.

    Use a positive symbol or exact positive x=t/s. Only 0 and -1 occur as
    letters, so the entire positive axis is on one real branch. The expansion
    includes c. For the original dimensionful integrals use double_box_integral.
    """
    if type(order) is not int or not 0 <= order <= 8:
        raise ValueError("Canonical order must be an integer from 0 to 8")
    if not isinstance(epsilon, s.Symbol) or not epsilon.is_commutative:
        raise TypeError("epsilon must be a commutative SymPy symbol")
    encode_expr(epsilon)
    x = _positive_argument(x, epsilon)
    values = canonical_coefficients(
        {0: A, -1: B}, {n: _boundary(n) for n in range(order + 1)}, x, 0, order
    )
    return tuple(s.Add(*(v[i] * epsilon**n for n, v in values.items())) for i in range(8))


# Propagator indices in the order of Eq. (1), including the two numerators.
_INDICES = (
    (0, 2, 0, 0, 0, 0, 0, 1, 2),
    (0, 0, 2, 0, 1, 0, 0, 0, 2),
    (0, 1, 0, 0, 1, 0, 1, 0, 2),
    (2, 0, 1, 0, 2, 0, 1, 0, 0),
    (1, 1, 1, 0, 0, 0, 0, 1, 2),
    (0, 1, 1, 0, 1, 0, 0, 1, 1),
    (1, 1, 1, 0, 1, 0, 1, 1, 1),
    (1, 1, 1, 0, 1, -1, 1, 1, 1),
)
_POLES = (2, 2, 3, 2, 3, 4, 4, 4)


def double_box_integral(
    master: int, x: s.Expr | int, epsilon: s.Symbol, *, through: int = 0, scale: s.Expr | int = 1
) -> ExpansionResult:
    """Undo the canonical normalization, using scale=-s and x=t/s.

    Includes exp(2 EulerGamma epsilon) in the loop measure. Inclusive target
    through + pole budget must not exceed eight. The leading pole may cancel.
    """
    if type(master) is not int or not 1 <= master <= 8:
        raise ValueError("Master number must be an integer from 1 to 8")
    if not isinstance(epsilon, s.Symbol):
        raise TypeError("epsilon must be a SymPy symbol")
    x, scale = _positive_argument(x, epsilon), _positive_argument(scale, epsilon)
    i = master - 1
    pole, indices = _POLES[i], _INDICES[i]
    power = sum(indices) - 4
    factor = (x, 1, 1, -1, -x, 1 + x, x, -1)[i]
    plan = plan_expansion(epsilon ** (-pole), epsilon, through)
    f = double_box(x, epsilon, plan.internal_order)[i]
    # Convolve before dropping the poles. Even the finite part generally
    # depends on every lower coefficient through the common scale.
    terms = [(-2 * s.log(scale)) ** j / s.factorial(j) for j in range(plan.internal_order + 1)]
    result = s.Add(
        *(
            epsilon ** (n - pole)
            * s.Add(*(terms[j] * f.coeff(epsilon, n - j) for j in range(n + 1)))
            / (factor * scale**power)
            for n in range(through + pole + 1)
        )
    )
    return ExpansionResult(
        result,
        epsilon,
        through,
        {
            "method": "massless-planar-double-box",
            "master": master,
            "indices": list(indices),
            "x": encode_expr(x),
            "minus_s": encode_expr(scale),
            "internal_order": plan.internal_order,
            "domain": "s<0, t<0, x=t/s",
            "dimension": "4-2*epsilon",
            "reference": "arXiv:2612.37797",
        },
    )
