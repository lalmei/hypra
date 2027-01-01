"""Coincident-argument Kampé de Fériet and Srivastava sums.

See Bargieła, arXiv:2612.37797, Eqs. (14) and (16). All symbolic
outputs are ordinary exact expressions. Finite jets in z are opt-in. See
``nested_hpl.expand_nested_hpl`` for exact nonterminating HPL expansions.
"""

from dataclasses import dataclass

import mpmath as mp
import sympy as s

from ..errors import IncompleteExpansionError, UnsupportedExpressionError
from .planning import plan_expansion


@dataclass(frozen=True)
class NestedNumericResult:
    """Real approximation with absolute series tail bound per Laurent coefficient.

    The bound excludes roundoff. The stability gap compares two working precisions.
    """

    value: s.Expr
    terms: int
    tail_bound: s.Float
    stability_gap: s.Float


def _exact(x):
    if isinstance(x, int) and not isinstance(x, bool):
        return s.Integer(x)
    if (
        not isinstance(x, s.Expr)
        or x.has(s.Float, s.nan, s.zoo, s.oo, -s.oo)
        or x.is_finite is False
    ):
        raise UnsupportedExpressionError("Use finite exact SymPy expressions or integers")
    return x


def _bounded(name, value, low, high):
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"{name} must be an integer from {low} through {high}")


def _affine(x, eps):
    if eps is None or x.is_Rational:
        return x, s.S.Zero
    x = x.expand()
    a, b = x.subs(eps, 0), x.coeff(eps)
    if not (a.is_Rational and b.is_Rational and x == a + b * eps):
        raise UnsupportedExpressionError("Parameters must be rational affine in epsilon")
    return a, b


def _prepare(levels, eps):
    """Pair each numerator factor with a denominator, including the inner factorial."""
    ratios, poles, stop = [], 0, None
    for upper, lower in levels:
        for x in upper:
            if x.is_Integer and x <= 0:
                stop = min(stop, -int(x)) if stop is not None else -int(x)
        row = []
        for x, y in zip(upper, lower, strict=True):
            a, b = _affine(x, eps)
            d, t = _affine(y, eps)
            if d.is_Integer and d <= 0 and (stop is None or -d < stop):
                if t == 0:
                    raise UnsupportedExpressionError("Fixed singular lower parameter")
                poles += 1
            row.append((a, b, d, t))
        ratios.append(row)
    return ratios, poles


def _scale(v, factors):
    """Multiply a jet by paired linear factors, excluding the moving pole powers."""
    for a, b, d, t in factors:
        if not d:
            d, t = t, 0
        previous = 0
        for k, x in enumerate(v):
            v[k] = (a * x + b * previous - (t * v[k - 1] if k else 0)) / d
            previous = x


def _tail(factors, states, n, z):
    # Once n+a >= 0 and n+d > |t|, an l1 majorant of every later
    # (n+a+b*eps)/(n+d+t*eps) jet is max(1, (n+a+|b|)/(n+d-|t|)).
    rho = abs(z)
    for a, b, d, t in factors:
        if a < 0 or d <= abs(t):
            return None
        rho *= max(1, (a + abs(b)) / (d - abs(t)))
    if rho >= 1:
        return None
    # Future |z|^n-weighted states are bounded by powers of rho U,
    # U the upper triangle of ones. Sum the first row of the geometric series.
    return abs(z) ** n * sum(
        rho * sum(map(abs, v)) / (1 - rho) ** (j + 1) for j, v in enumerate(states)
    )


def _sum(rows, z, initial, poles, limit, ctx=None, tol=None):
    """Accumulate T_0. T_j is the product of the first j+1 Pochhammer
    ratios at n times the remaining nested sums, excluding z**n.
    T_j(n+1) = R_0(n)...R_j(n) T_j(n) + T_{j+1}(n+1).
    """
    if ctx is not None:
        z = ctx.mpf(z)
        initial = list(map(ctx.mpf, initial))

        # Add n to negative bases *exactly* before converting. Otherwise
        # -k + delta can round to -k and look like a termination or pole.
        def base(a):
            return a if a < 0 else ctx.mpf(a)

        rows = [[(base(a), ctx.mpf(b), base(d), ctx.mpf(t)) for a, b, d, t in row] for row in rows]

    def offset(a):
        return ctx.mpf(n + a) if ctx is not None and isinstance(a, s.Rational) else n + a

    states = [initial.copy() for _ in rows]
    width = len(initial)
    total = [0] * width
    # Every time a moving denominator hits zero, the stored state
    # gains one power of eps. Align it to the final budget on addition.
    remaining = poles
    for n in range(limit):
        power = z**n
        for k in range(remaining, width):
            total[k] += power * states[0][k - remaining]
        if not z or (ctx is None and n + 1 == limit):
            return total, n + 1, 0

        factors, hits = [], 0
        for j, row in enumerate(rows):
            if any(n + a == 0 and b == 0 for a, b, _, _ in row):
                # A terminated inner series freezes its partial sum.
                states = states[:j]
                rows = rows[:j]
                break
            factors.extend((offset(a), b, offset(d), t) for a, b, d, t in row)
        if not states:
            return total, n + 1, 0
        if ctx is not None and not remaining and n % 4 == 0:
            tail = _tail(factors, states, n, z)
            if tail is not None and tail < tol:
                return total, n + 1, tail

        for j in reversed(range(len(states))):
            v = states[j]
            _scale(v, factors)
            if hits:
                v[:] = ([0] * hits + v)[:width]
            if j + 1 < len(states):
                states[j] = [x + y for x, y in zip(v, states[j + 1], strict=True)]
            hits += sum(n + d == 0 for _, _, d, _ in rows[j])
            del factors[-len(rows[j]) :]
        remaining -= hits
    raise IncompleteExpansionError(f"Series tail did not converge in {limit} terms")


@dataclass(frozen=True)
class NestedHypergeometric:
    """A coincident-argument sum. Construct with kampe_de_feriet or srivastava."""

    levels: tuple
    z: s.Expr

    def __post_init__(self):
        levels = tuple((tuple(map(_exact, u)), tuple(map(_exact, d))) for u, d in self.levels)
        object.__setattr__(self, "levels", levels)
        object.__setattr__(self, "z", _exact(self.z))
        if len(self.levels) not in (2, 3):
            raise UnsupportedExpressionError("Expected two or three nested levels")
        for j, (upper, lower) in enumerate(self.levels):
            if len(upper) != len(lower) or not 1 <= len(upper) <= 8:
                raise UnsupportedExpressionError("Invalid nested parameter counts")
            if (not j and len(upper) != 2) or (j and lower[-1] != 1):
                raise UnsupportedExpressionError("Expected two outer pairs and inner factorials")

    def _degree(self, degree):
        if degree is None:
            stops = [-int(x) for x in self.levels[0][0] if x.is_Integer and x <= 0]
            if self.z == 0:
                stops.append(0)
            if not stops:
                raise UnsupportedExpressionError("Nonterminating series needs an explicit degree")
            degree = min(stops)
        _bounded("degree", degree, 0, 512)
        return degree

    def taylor(self, degree: int) -> s.Expr:
        """Exact z polynomial through degree inclusive, with generic parameters."""
        rows, _ = _prepare(self.levels, None)
        terms, _, _ = _sum(rows, self.z, [s.S.One], 0, self._degree(degree) + 1)
        return s.sympify(terms[0])

    def terminating(self) -> s.Expr:
        """Complete finite expression when an outer upper parameter terminates."""
        return self.taylor(self._degree(None))

    def _plan(self, epsilon, through, prefactor):
        if not isinstance(epsilon, s.Symbol) or self.z.has(epsilon):
            raise UnsupportedExpressionError("Require a symbol and epsilon-independent z")
        rows, poles = _prepare(self.levels, epsilon)
        prefactor = _exact(prefactor)
        if (
            prefactor.free_symbols - {epsilon}
            or not prefactor.is_rational_function(epsilon)
            or any(
                s.Poly(t, epsilon).domain not in (s.QQ, s.ZZ) for t in prefactor.as_numer_denom()
            )
        ):
            raise UnsupportedExpressionError("Use a rational prefactor in epsilon")
        plan = plan_expansion(
            s.Mul(epsilon ** (-poles), prefactor, evaluate=False), epsilon, through
        )
        _bounded("internal order", plan.internal_order, 0, 32)
        scaled = s.cancel(prefactor * epsilon ** (plan.pole_bound - poles))
        poly = scaled.series(epsilon, 0, plan.internal_order + 1).removeO().expand()
        initial = [poly.coeff(epsilon, i) for i in range(plan.internal_order + 1)]
        if not all(x.is_Rational for x in initial):
            raise UnsupportedExpressionError("Use rational prefactor coefficients")
        return rows, poles, plan, initial

    def expand(self, epsilon, through, *, degree=None, prefactor=1) -> s.Expr:
        """Exact inclusive Laurent polynomial of prefactor times this sum.

        Requires termination or an explicit inclusive Taylor degree in z.
        Parameters are rational affine in epsilon. The prefactor is in Q(epsilon).
        """
        degree = self._degree(degree)
        rows, poles, plan, initial = self._plan(epsilon, through, prefactor)
        values, _, _ = _sum(rows, self.z, initial, poles, degree + 1)
        return s.Add(
            *(
                values[i] * epsilon ** (i - plan.pole_bound)
                for i in range(through + plan.pole_bound + 1)
            )
        )

    def evaluate(self, *, dps=50, max_terms=10000) -> NestedNumericResult:
        """Sum at fixed rational parameters and rational -1 < z < 1."""
        return self.laurent(s.Dummy(), 0, dps=dps, max_terms=max_terms)

    def laurent(
        self, epsilon, through, *, dps=50, max_terms=10000, prefactor=1
    ) -> NestedNumericResult:
        """Sum each requested Laurent coefficient, including the highest power.

        Inputs as for expand, with rational -1 < z < 1. No continuation or
        asymptotic acceleration. Raises on an unresolved tail or precision loss.
        """
        _bounded("dps", dps, 1, 500)
        _bounded("max_terms", max_terms, 1, 100000)
        if not self.z.is_Rational or abs(self.z) >= 1:
            raise UnsupportedExpressionError("Require rational -1 < z < 1")
        rows, poles, plan, initial = self._plan(epsilon, through, prefactor)
        ctx = mp.mp.clone()
        ctx.dps = dps + 15
        tol = ctx.mpf(10) ** (-dps - 5)
        first, _, _ = _sum(rows, self.z, initial, poles, max_terms, ctx, tol)
        ctx.dps += 20
        values, terms, tail = _sum(rows, self.z, initial, poles, max_terms, ctx, tol)
        gap = max(abs(x - y) for x, y in zip(values, first, strict=True))
        if gap > 10 * tol:
            raise IncompleteExpansionError("Insufficient working precision for nested series")

        def number(x):
            return s.Float(ctx.nstr(x, dps + 8), dps + 8)

        value = s.Add(
            *(
                number(values[i]) * epsilon ** (i - plan.pole_bound)
                for i in range(through + plan.pole_bound + 1)
            )
        )
        return NestedNumericResult(value, terms, number(tail), number(gap))


def kampe_de_feriet(a, alpha, b, beta, z) -> NestedHypergeometric:
    """Eq. (14) K with two outer pairs and q upper / q-1 lower inner parameters."""
    return NestedHypergeometric(((a, alpha), (b, (*beta, 1))), z)


def srivastava(a, alpha, b, beta, c, gamma, z) -> NestedHypergeometric:
    """Eq. (16) S with a further p upper / p-1 lower innermost sum."""
    return NestedHypergeometric(((a, alpha), (b, (*beta, 1)), (c, (*gamma, 1))), z)
