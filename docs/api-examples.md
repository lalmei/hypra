# API examples

## Appell expansion with a double pole

```python
import sympy as s
from hypra import expand_epsilon

eps = s.Symbol("eps")
r = s.Symbol("r", real=True)
F = s.appellf1(-eps, eps, 1, 1-eps, -1, r)
finite = expand_epsilon(F/eps**2, eps, through=0, assumptions=(r > 0) & (r < 1))
assert finite.coefficient(-2) == 1
print(finite.coefficient(-1))
print(finite.coefficient(0))
```

For the literal printed integrand of Smirnov (A.34), \(r=T/(T+m^2)\).
The native backend recognizes both orderings of the parameter/argument pairs.
It uses the Gauss boundary at zero and requires \(0<r<1\) in the interior.
The first coefficient of \(F\) is \(\log(1-r)=-H_1(r)\). The double pole
requires two Appell coefficients beyond the leading one. The supported maximum
Appell depth is four, after accounting for prefactor poles and the configured
native order limit.

The Euler integral gives an independent derivation. For \(\Re\epsilon<0\),
write \(F=\int_0^1 w/(1-rt)\,dt\) and \(G=\int_0^1 w\,dt\), where
\(w=-\epsilon t^{-1-\epsilon}(1+t)^{-\epsilon}\). Under the integral,
\((1+r)\partial_r F-\epsilon[F+2(F-G)/r]\) has integrand

\[
-\epsilon\,\partial_t
\frac{t^{-\epsilon}(1+t)^{1-\epsilon}}{1-rt}.
\]

The lower endpoint vanishes. The upper endpoint gives
\(-\epsilon 2^{1-\epsilon}/(1-r)\), establishing the recurrence by
continuation to a neighborhood of zero. For \(Y=(F,G,2^{-\epsilon})^T\),
partial fractions give first rows \((2,-2,0)\), \((0,0,-1)\) and
\((-1,2,-1)\) for letters \(0,1,-1\). All other rows vanish. The zero
residue annihilates \(Y(0)\), so the apparent pole of \((F-G)/r\) is
removable. The native Appell expansion passes this system to the same
coefficient integrator used by the public canonical-system solver. [Euler representation, DLMF 16.15.1](https://dlmf.nist.gov/16.15.E1)

Run the public comparison with `uv run python examples/dimensional_expansions.py`.

## Exact epsilon expansion

```python title="Exact expansion with an explicit real domain" linenums="1" hl_lines="6-8 11"
import sympy as s
from hypra import expand_epsilon

eps, z = s.symbols("eps z")
P = s.hyper([1, -eps], [1 - 2*eps], z)
result = expand_epsilon(
    P, eps, through=2, assumptions=s.And(z > 0, z < 1)
)
print(result.expression)       # Includes O(eps**3)
print(result.polynomial)       # No remainder
print(result.coefficient(2))   # Exact quadratic coefficient
print(result.latex())
```

`through=2` includes **every Laurent term through epsilon squared**, including
negative powers. For `gamma(eps)*P`, the planner requests a deeper expansion of
`P` before multiplying and truncating; do not expand factors independently at
insufficient depth.

At a negative real argument the default domain gives the real continuation
from the origin. For example, the linear coefficient of
`hyper([1, eps], [1 + eps], -1/2)` is `-log(3/2)`.

```python
argument = -s.Rational(1, 2)
result = expand_epsilon(s.hyper([1, eps], [1 + eps], argument), eps, through=1)
assert s.simplify(result.coefficient(1) + s.log(s.Rational(3, 2))) == 0
```

## Gauss boundary at minus one

```python
import sympy as s
from hypra import HPL, decode_expr, encode_expr, expand_epsilon

eps = s.Symbol("eps")
G = s.hyper([-eps, eps], [1 - eps], -1)
g = expand_epsilon(G, eps, through=3)
assert decode_expr(encode_expr(g.polynomial)) == g.polynomial
half = HPL((0, 1, 1), s.S.Half)
value = s.zeta(3) / 8 - s.log(2)**3 / 6
assert g.coefficient(3).subs(half, value) == 5 * s.zeta(3) / 8
```

At this boundary the first three coefficients are 1, 0 and
\(\pi^2/12\). Hypra expresses positive-integer Dirichlet eta constants
using \(\eta(1)=\log 2\) and \(\eta(n)=(1-2^{1-n})\zeta(n)\) for \(n>1\).

## Hypergeometric unit endpoints

```python
import sympy as s
from hypra import NativeConfig, expand_epsilon, hypergeometric

eps = s.Symbol("eps", real=True)
convergent = hypergeometric([1, 1, 1 + eps], [2, 2 + eps], 1)
result = expand_epsilon(convergent, eps, through=1)
assert result.coefficient(0) == s.zeta(2)
assert result.coefficient(1) == s.zeta(2) - s.zeta(3)

negative_excess = hypergeometric([1, 1, 1], [2, eps], 1)
result = expand_epsilon(
    negative_excess, eps, through=-2,
    config=NativeConfig(unit_endpoint="meromorphic"),
)
assert result.coefficient(-2) == -1

fixed_excess = hypergeometric([1, 1], [2], 1)
result = expand_epsilon(
    fixed_excess, eps, through=0,
    config=NativeConfig(unit_endpoint="meromorphic", unit_excess_shift=1),
)
assert result.coefficient(-1) == 1
assert result.coefficient(0) == 1
```

The first series converges on a neighborhood of `eps=0`. The second uses
meromorphic continuation in the parameters at fixed `z=1`. The final
example adds `eps` to the sole lower parameter before continuation,
specifying the path used to extract the Laurent coefficients. See the
[endpoint conditions](endpoints.md) for convergence criteria and resource
limits.

## A canonical system with noncommuting residues

```python
import sympy as s
from hypra import HPL, solve_canonical_system

z, eps = s.symbols("z eps")
residues = {0: s.Matrix([[0, 1], [0, 0]]), 1: s.Matrix([[0, 0], [1, 0]])}
u, v = solve_canonical_system(residues, [1, 0], z, eps, through=3)
print(u.polynomial, v.polynomial)
assert v.coefficient(3) == HPL((1, 0, 1), z)
```

Supply constant rational square matrices acting on the left of a column
vector. The kernels for \(0,1,-1\) are \(1/z,1/(1-z),1/(1+z)\) on
\(0<z<1\). Each integration prepends the kernel letter. The boundary
specifies the constant term in powers of \(z\) and \(\log z\) as
\(z\to0^+\). Thus a pole boundary \(1/\epsilon\) with scalar residue
\(A_0=1\) gives \(z^\epsilon/\epsilon\), including divergent logarithms.
An exact Laurent polynomial specifies zero for every omitted power. Supply
a SymPy order remainder or an `ExpansionResult` to mark the first unknown
power explicitly. Each returned component certifies the requested order.
The solver allows 24 integration steps from the lowest contributing power and
16,384 distinct HPL words per coefficient.

## Exact expansion at a complex point

```python
import sympy as s
from hypra import NativeConfig, expand_epsilon, hypergeometric

eps = s.Symbol("eps")
P = hypergeometric([1, -eps], [1 - 2*eps], 2*s.I)
result = expand_epsilon(
    P, eps, through=1,
    config=NativeConfig(argument_domain="principal-cut-plane"),
)
assert result.coefficient(1) == s.log(1 - 2*s.I)
```

This argument lies outside the unit disk and off the real cuts. See the
[exact domain rules](scope.md#principal-complex-arguments) for branch choices.

## Threshold distributions and Mellin moments

Run the first moment example with `uv run python examples/threshold_mellin.py`.

```python
import sympy as s
from hypra import EndpointDelta, PlusDistribution, expand_endpoint_distribution, mellin_moment

z, eps = s.symbols("z eps")
d = expand_endpoint_distribution((1 + z**2)*(1-z)**(-1-2*eps), z, eps, through=1)
assert d.coefficient(-1) == -EndpointDelta(z)
assert s.expand(d.coefficient(0) - 2*PlusDistribution(0, z) + 1 + z) == 0
m = mellin_moment(d, z, 1)
assert m.polynomial == -1/eps - s.Rational(3, 2) - 7*eps/2
N = s.Symbol("N", integer=True, positive=True)
assert mellin_moment(PlusDistribution(0, z), z, N) == -s.harmonic(N - 1)
```

On \([0,1]\), `EndpointDelta(z)` acts on a test function by returning its
value at one. `PlusDistribution(k, z)` integrates
\(\log^k(1-z)[\phi(z)-\phi(1)]/(1-z)\). Ordinary terms in the same coefficient
are densities integrated against \(\phi(z)\). This operation accepts finite
sums of \(P(z)(1-z)^{-1+a\epsilon}\) for exact polynomials independent of
the regulator and nonzero rational \(a\), through order 12. Use
`expand_epsilon` for pointwise expansion. Mellin moments use
\(\phi(z)=z^{N-1}\) for positive integers or symbols with both assumptions.

## Exact HPL objects and endpoint constants

```python title="Lossless HPL transport and exact endpoint constants"
import sympy as s
from hypra import HPL, encode_expr, decode_expr
from hypra import hpl_at_one, hpl_alternating_at_one

z = s.Symbol("z")
h = HPL((0, 1, -1), z)
assert decode_expr(encode_expr(h)) == h
print(s.diff(h, z))
print(hpl_at_one((0, 0, 1)))        # zeta(3)
print(hpl_alternating_at_one((-1,)))  # log(2)
```

HPL expanded letters are `0, 1, -1`, with kernels `1/t`, `1/(1-t)`,
`1/(1+t)`. Thus `H_1(z)=-log(1-z)`. Constructors preserve symbolic words;
reductions are separate operations with documented domains.

## High-precision numerical values

```python title="Explicit complex branch and numerical accuracy metadata"
import sympy as s
from hypra import evaluate_hpl

real = evaluate_hpl((1, 0), s.Rational(1, 3), dps=60)
complex_value = evaluate_hpl(
    (0, 1, -1), s.Rational(1, 4) + s.I/5,
    domain="principal-disk", dps=60,
)
print(real.value, real.tail_bound, real.stability_gap)
```

The default numerical domain is the real interval. Complex mode must be
selected explicitly and excludes its branch cut and unit-circle boundary.
Tail bounds concern truncation, not certified floating-point roundoff.
See [numerical conventions](hpl-numerics.md) and the separate
[radial-continuation API](hpl-continuation.md).

## Validate locally

```sh
uv run pytest -q
uv run ruff check .
uv run python scripts/validate.py --numeric --output-dir reports/local
```

The optional real-backend tests require an independently installed, licensed
Wolfram environment plus external HypExp/HPL. Skipped real-backend tests must
not be reported as a validated Mathematica comparison.
