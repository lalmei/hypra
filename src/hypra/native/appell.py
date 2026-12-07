"""Literal Smirnov (A.34) Appell F1 family on the real interval."""

from typing import cast

import sympy as s

from ..errors import UnsupportedExpressionError
from ..symbolic import reduce_known_hpl

# Bound the number of iterated-integral words and the Gauss boundary calculation.
MAX_APPELL_ORDER = 4


def appell_argument(atom, eps):
    """Identify the family, allowing SymPy to reorder paired parameters/arguments."""
    a, b1, b2, c, x, y = atom.args
    if a == -eps and c == 1 - eps:
        for first, second, fixed, r in ((b1, b2, x, y), (b2, b1, y, x)):
            if first == eps and second == 1 and fixed == -1 and not r.has(eps):
                return r
    raise UnsupportedExpressionError(
        "Supported Appell family is F1(-eps; eps, 1; 1-eps; -1, r) with epsilon-independent r"
    )


def expand_appell(atom, eps, order, assumptions):
    from ..canonical_system import canonical_coefficients
    from .atom import _inside_interval, expand_atom
    from .planning import laurent_coefficient

    r = appell_argument(atom, eps)
    if r != 0 and not _inside_interval(r, assumptions):
        raise UnsupportedExpressionError("Appell expansion requires r = 0 or 0 < r < 1")
    if order > MAX_APPELL_ORDER:
        raise UnsupportedExpressionError(
            f"Appell internal order {order} exceeds supported limit {MAX_APPELL_ORDER}"
        )
    gauss = cast(s.Expr, expand_atom(s.hyper([-eps, eps], [1 - eps], -1), eps, order, assumptions))
    if r == 0:
        return gauss

    # Y = (F, G, 2**(-eps)), with G the r-independent Gauss boundary.
    # The zero-letter row annihilates Y(0) coefficient by coefficient.
    residues = {
        0: s.Matrix([[2, -2, 0], [0, 0, 0], [0, 0, 0]]),
        1: s.Matrix([[0, 0, -1], [0, 0, 0], [0, 0, 0]]),
        -1: s.Matrix([[-1, 2, -1], [0, 0, 0], [0, 0, 0]]),
    }
    boundary = {}
    for power in range(order + 1):
        g = laurent_coefficient(gauss, eps, power)
        boundary[power] = s.Matrix([g, g, (-s.log(2)) ** power / s.factorial(power)])
    z = s.Dummy("appell_argument", positive=True)
    coefficients = canonical_coefficients(residues, boundary, z, 0, order)
    polynomial = s.Add(*(eps**k * coefficients[k][0] for k in range(order + 1)))
    return reduce_known_hpl(polynomial).xreplace({z: r})
