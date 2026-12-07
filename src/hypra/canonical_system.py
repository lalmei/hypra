"""One-variable rational canonical systems on the positive real interval (0, 1)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import cast

import sympy as s

from .api import ExpansionResult
from .errors import IncompleteExpansionError, UnsupportedExpressionError
from .hpl.algebra import _MAX_TERMS, _MAX_WEIGHT, _h
from .serialization import encode_expr


def canonical_coefficients(residues, boundary_coefficients, z, lowest, through):
    """Integrate known Laurent boundary vectors by prepending one HPL letter.

    A word labels its whole column of coefficients. Multiplying the column
    on the left *before* prepending the letter keeps matrix order explicit.
    Each nonempty word has zero tangential constant, even an all-zero word.
    """
    if not boundary_coefficients:
        return {}
    if through - lowest > _MAX_WEIGHT:
        raise UnsupportedExpressionError(f"Canonical integration depth exceeds {_MAX_WEIGHT}")
    dimension = next(iter(boundary_coefficients.values())).rows
    previous = {}
    coefficients = {}
    for power in range(lowest, through + 1):
        words = {}
        boundary = boundary_coefficients.get(power)
        if boundary is not None and boundary.is_zero_matrix is not True:
            words[()] = boundary
        for letter, residue in residues.items():
            for tail, vector in previous.items():
                contribution = residue * vector
                if contribution.is_zero_matrix is not True:
                    words[(letter, *tail)] = contribution
                    if len(words) > _MAX_TERMS:
                        raise UnsupportedExpressionError("Canonical HPL word budget exceeded")
        terms = [[] for _ in range(dimension)]
        for word, vector in words.items():
            hpl = _h(word, z)
            for row, scalar in enumerate(vector):
                if scalar != 0:
                    terms[row].append(scalar * hpl)
        coefficients[power] = s.ImmutableMatrix([s.Add(*row_terms) for row_terms in terms])
        previous = words
    return coefficients


def _boundary_terms(entry, z, epsilon, through, index):
    known_through = None
    if isinstance(entry, ExpansionResult):
        if entry.epsilon != epsilon:
            raise ValueError(f"Boundary component {index} uses a different regulator")
        known_through, entry = entry.through, entry.polynomial
    elif type(entry) is int:
        entry = s.Integer(entry)
    if not isinstance(entry, s.Expr):
        raise TypeError("Boundary components must be exact Laurent polynomials or expansions")
    remainder = entry.getO()
    if isinstance(remainder, s.Order):
        _, exponent = cast(s.Expr, remainder.expr).as_coeff_exponent(epsilon)
        if (
            remainder.variables != (epsilon,)
            or remainder.point != (0,)
            or not isinstance(exponent, s.Integer)
            or remainder.expr != epsilon**exponent
        ):
            raise UnsupportedExpressionError("Expected an integer-power remainder at epsilon=0")
        remainder_through = int(exponent) - 1
        known_through = (
            remainder_through if known_through is None else min(known_through, remainder_through)
        )
        entry = entry.removeO()
    if known_through is not None and through > known_through:
        raise IncompleteExpansionError(
            f"Boundary component {index} is known only through {known_through}; requested {through}"
        )
    if entry.has(z, s.Float, s.oo, -s.oo, s.zoo, s.nan):
        raise UnsupportedExpressionError("Boundary data must be exact, finite and independent of z")
    encode_expr(entry)
    coefficients = {}
    for term in s.Add.make_args(entry.expand()):
        coefficient, exponent = term.as_coeff_exponent(epsilon)
        if coefficient.has(epsilon) or not isinstance(exponent, s.Integer):
            raise UnsupportedExpressionError("Boundary data must be finite Laurent polynomials")
        if coefficient != 0 and exponent <= through:
            n = int(exponent)
            coefficients[n] = coefficients.get(n, s.S.Zero) + coefficient
    return coefficients


def solve_canonical_system(
    residues: Mapping[int, s.MatrixBase],
    boundary: Sequence[int | s.Expr | ExpansionResult] | s.MatrixBase,
    z: s.Symbol,
    epsilon: s.Symbol,
    *,
    through: int,
) -> tuple[ExpansionResult, ...]:
    """Solve dI/dz = epsilon (A0/z + A1/(1-z) + A[-1]/(1+z)) I.

    Supply a mapping from letters to constant square rational SymPy matrices
    (omitted residues are zero) and one boundary entry per row. Each entry
    specifies the constant in the positive-real tangential expansion at zero.
    Finite Laurent polynomials are exact. An ExpansionResult or an explicit
    O(epsilon**k) supplies known coefficients only up to its stated precision.

    Returns one ExpansionResult per component through the inclusive target on
    0 < z < 1. From the lowest contributing boundary power, at most 24 steps
    and 16384 distinct HPL words per coefficient are supported.
    """
    if not isinstance(z, s.Symbol) or not isinstance(epsilon, s.Symbol) or z == epsilon:
        raise TypeError("z and epsilon must be distinct SymPy symbols")
    encode_expr(z)
    encode_expr(epsilon)
    if z.is_positive is False or z.is_integer is True or (1 - z).is_positive is False:
        raise UnsupportedExpressionError("The canonical variable must admit 0 < z < 1")
    if type(through) is not int:
        raise TypeError("through must be an integer inclusive Laurent order")
    if isinstance(boundary, s.MatrixBase):
        if boundary.cols != 1:
            raise ValueError("The boundary must be a column vector")
    elif not isinstance(boundary, Sequence) or isinstance(boundary, (str, bytes)):
        raise TypeError("The boundary must be a sequence or column vector")
    if not len(boundary):
        raise ValueError("The boundary vector must be nonempty")
    if not isinstance(residues, Mapping):
        raise TypeError("residues must map HPL letters to rational SymPy matrices")
    for letter, matrix in residues.items():
        if (
            isinstance(letter, bool)
            or not isinstance(letter, (int, s.Integer))
            or letter not in (-1, 0, 1)
        ):
            raise ValueError("Canonical residue letters must be exact integers -1, 0 or 1")
        if not isinstance(matrix, s.MatrixBase) or matrix.shape != (len(boundary), len(boundary)):
            raise ValueError("Residues must be square SymPy matrices matching the boundary vector")
        if any(not isinstance(value, s.Rational) for value in matrix):
            raise UnsupportedExpressionError("Residue entries must be exact rational numbers")

    entries = [
        _boundary_terms(boundary[row], z, epsilon, through, row) for row in range(len(boundary))
    ]
    powers = {power for entry in entries for power in entry}
    vectors = {
        power: s.ImmutableMatrix([entry.get(power, s.S.Zero) for entry in entries])
        for power in powers
    }
    solution = canonical_coefficients(residues, vectors, z, min(powers, default=through), through)
    return tuple(
        ExpansionResult(
            s.Add(*(column[row] * epsilon**power for power, column in solution.items())),
            epsilon,
            through,
            {
                "method": "canonical-system",
                "component": row,
                "domain": "0<z<1",
                "boundary": "positive-real tangential constant at zero",
            },
        )
        for row in range(len(boundary))
    )
