"""Exact public checks for one-variable canonical master-integral systems."""

import pytest
import sympy as s

from hypra import (
    HPL,
    IncompleteExpansionError,
    UnsupportedExpressionError,
    decode_expr,
    expand_epsilon,
    reduce_hpl_to_known_functions,
    solve_canonical_system,
)

z, eps = s.symbols("z eps", real=True)


def test_noncommuting_residues_have_ordered_words_and_correct_germ():
    a0 = s.Matrix([[0, 1], [0, 0]])
    a1 = a0.T
    boundary = s.Matrix([1, 0])
    result = solve_canonical_system({0: a0, 1: a1}, boundary, z, eps, through=3)
    columns = [s.Matrix([component.coefficient(n) for component in result]) for n in range(4)]
    assert columns == [
        boundary,
        s.Matrix([0, HPL((1,), z)]),
        s.Matrix([HPL((0, 1), z), 0]),
        s.Matrix([0, HPL((1, 0, 1), z)]),
    ]
    kernel = a0 / z + a1 / (1 - z)
    assert columns[0].diff(z) == s.zeros(2, 1)
    for n in range(1, 4):
        residual = columns[n].diff(z) - kernel * columns[n - 1]
        assert residual.applyfunc(s.cancel) == s.zeros(2, 1)
    for row, component in enumerate(result):
        assert component.polynomial.series(z, 0, 1).removeO() == boundary[row]
        assert component.through == 3
        assert decode_expr(component.to_dict()["polynomial"]) == component.polynomial


@pytest.mark.parametrize(("letter", "base", "power"), [(0, z, -1), (-1, 1 + z, 0)])
def test_scalar_exponentials_including_singular_tangential_point(letter, base, power):
    (solution,) = solve_canonical_system({letter: s.eye(1)}, [eps**power], z, eps, through=3)
    for n in range(power, 4):
        actual = reduce_hpl_to_known_functions(solution.coefficient(n), z, domain="0<z<1")
        expected = (base**eps * eps**power).series(eps, 0, 4).removeO().expand().coeff(eps, n)
        assert s.expand(actual - expected) == 0


def test_exact_zeros_and_truncated_boundaries():
    boundary = [s.Order(eps**2), 1 / eps + eps + s.Order(eps**2)]
    outputs = solve_canonical_system({}, boundary, z, eps, through=1)
    assert [out.polynomial for out in outputs] == [0, 1 / eps + eps]
    with pytest.raises(IncompleteExpansionError, match="component 0.*known only through 1"):
        solve_canonical_system({}, boundary, z, eps, through=2)
    known = expand_epsilon(1 + eps, eps, through=2)
    with pytest.raises(IncompleteExpansionError, match="component 1.*known only through 2"):
        solve_canonical_system({}, [0, known], z, eps, through=3)
    with pytest.raises(ValueError, match="different regulator"):
        solve_canonical_system({}, [known], z, s.Symbol("other"), through=1)
    (zero,) = solve_canonical_system({0: s.eye(1)}, [0], z, eps, through=3)
    assert zero.through == 3 and zero.polynomial == 0


@pytest.mark.parametrize(
    ("residues", "boundary", "error", "diagnostic"),
    [
        ({True: s.eye(1)}, [1], ValueError, "letters"),
        ({2: s.eye(1)}, [1], ValueError, "letters"),
        ({0: s.eye(2)}, [1], ValueError, "square"),
        ({0: s.Matrix([[s.Float(1)]])}, [1], UnsupportedExpressionError, "rational"),
        ({0: s.Matrix([[z]])}, [1], UnsupportedExpressionError, "rational"),
        ({}, [s.Float(1)], UnsupportedExpressionError, "exact"),
        ({}, [z], UnsupportedExpressionError, "independent"),
        ({}, [1 / (1 + eps)], UnsupportedExpressionError, "Laurent"),
        ({}, [1 + s.Order(eps ** s.Rational(3, 2))], UnsupportedExpressionError, "remainder"),
        ({}, s.Matrix([[1, 0]]), ValueError, "column"),
        ({}, [], ValueError, "nonempty"),
    ],
)
def test_invalid_systems(residues, boundary, error, diagnostic):
    with pytest.raises(error, match=diagnostic):
        solve_canonical_system(residues, boundary, z, eps, through=1)


def test_excessive_depth_reports_failure_including_pole_shift():
    with pytest.raises(UnsupportedExpressionError, match="depth exceeds 24"):
        solve_canonical_system({0: s.eye(1)}, [1 / eps], z, eps, through=24)


@pytest.mark.parametrize("invalid_z", [s.Symbol("x", integer=True), s.Symbol("x", negative=True)])
def test_domain_must_admit_an_interior_point(invalid_z):
    with pytest.raises(UnsupportedExpressionError, match="0 < z < 1"):
        solve_canonical_system({0: s.eye(1)}, [1], invalid_z, eps, through=1)
