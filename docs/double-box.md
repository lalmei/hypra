# Massless planar double box

Hypra provides the eight canonical master integrals for the massless planar
two-loop double box in $d=4-2\epsilon$, together with the conversion back to
the propagator integrals. The kinematic variable is $x=t/s$, in the Euclidean
region $s<0,\ t<0$, so $x>0$. The canonical system uses letters $0$ and
$-1$. Both kernels are regular for every $x>0$.

We use Henn's basis with Bargieła's propagator numbering and normalization.
In the table, the indices are powers of
$(\mathcal D_1,\ldots,\mathcal D_9)$, and $S=-s>0$. Each row gives
$f_i=\epsilon^{p_i}S^{q_i+2\epsilon}r_i(x)\,I_{\boldsymbol n_i}$.
The input `scale` is $S$.

| Master | Propagator indices | $p_i$ | $q_i=\sum n_j-4$ | $r_i(x)$ |
| --- | --- | ---: | ---: | --- |
| 1 | `(0, 2, 0, 0, 0, 0, 0, 1, 2)` | 2 | 1 | `x` |
| 2 | `(0, 0, 2, 0, 1, 0, 0, 0, 2)` | 2 | 1 | `1` |
| 3 | `(0, 1, 0, 0, 1, 0, 1, 0, 2)` | 3 | 1 | `1` |
| 4 | `(2, 0, 1, 0, 2, 0, 1, 0, 0)` | 2 | 2 | `-1` |
| 5 | `(1, 1, 1, 0, 0, 0, 0, 1, 2)` | 3 | 2 | `-x` |
| 6 | `(0, 1, 1, 0, 1, 0, 0, 1, 1)` | 4 | 1 | `1 + x` |
| 7 | `(1, 1, 1, 0, 1, 0, 1, 1, 1)` | 4 | 3 | `x` |
| 8 | `(1, 1, 1, 0, 1, -1, 1, 1, 1)` | 4 | 2 | `-1` |

## Python

Call `double_box_integral` directly to get an `ExpansionResult` for the original
dimensionful integral. `through` is the highest inclusive power of epsilon in
the result, after poles are retained.

```python
import sympy as sp
from hypra.double_box import double_box_integral

eps = sp.Symbol("epsilon")
result = double_box_integral(7, sp.Rational(2, 5), eps, through=0, scale=1)
print(result.coefficient(0).evalf(24))  # -353.241058091249029401898
```

The function `hypra.double_box.double_box(x, epsilon, order)` returns all eight
canonical $f_i$ as exact polynomials through `order`, from 0 to 8. Its
normalization includes
$c=e^{2\gamma_E\epsilon}\Gamma(1-\epsilon)^3\Gamma(1+2\epsilon)/\Gamma(1-3\epsilon)$.
At $x=1$ use `hpl_alternating_at_one` for numerical substitution. For $x>1$
use `evaluate_hpl_boundary` with a declared side. The two sides agree for
this alphabet. Plain HPL `.evalf()` covers the open real interval $(0,1)$.

## Command line

The CLI accepts rational kinematics and scale and prints a JSON expansion.

```sh
uv run hypra double-box 7 --x 2/5 --scale 1 --through 0
```

This computes the inclusive expansion through the finite term and returns the
propagator integral in JSON form.

## Domain and resource limits

The symbolic expansion requires an exact, finite, positive, regulator-independent $x$ and positive scale $S$. Floats, regulator-dependent
kinematics and points outside the Euclidean region are rejected. Canonical
order is limited to 0 through 8. For a requested integral coefficient, the
internal canonical order is `through + pole order` and must be at most 8.
The pole budget can be higher than the actual leading pole if terms cancel.

`evaluate_double_box` is a separate direct finite-regulator numerical route. It
requires exact rational $1/32\le x\le32$,
$10^{-30}\le|\epsilon|\le1/4$, and 10 through 80 requested decimal digits.
Its result is an approximation without certified floating-point error.

The nested $K$ and $S$ sums support exact symbolic expressions and opt-in
finite Taylor jets. Their direct series evaluation requires rational
$-1<z<1$. The nested HPL expansion is restricted to $0<z<1$, rational
affine parameters, integer bases 0 through 4, at most ten parameter pairs,
base-shift budget 12, and internal regulator order 8. Series evaluation raises
an incomplete-expansion error if its tail does not converge within the term
budget. These guards prevent unsupported continuation and unbounded symbolic
work.

## Coincident sums

To compute the first Kampé de Fériet function in Eq. (18) as a function of
$z=x/(1+x)$, expand the entire series with `expand_nested_hpl`.

```python
import sympy as sp
from hypra import kampe_de_feriet, expand_nested_hpl

z, e = sp.symbols("z e")
k = kampe_de_feriet((1, 1+e), (2+2*e, 1-e), (1+2*e, -e), (1+e,), z)
print(expand_nested_hpl(k, e, through=1).expression)
```

The leading term is $-\log(1-z)/z$. For `srivastava`, insert an additional
upper and lower block before the argument. Each inner factorial is implicit.
Use `.terminating()` for a complete finite sum and `.taylor(degree)` for an
explicit polynomial in the argument. The method `.expand(e, through, degree=N)`
expands only that polynomial. The maximum degree is 512. At rational arguments
`.evaluate()` and `.laurent(e, through)` return numerical values with series
tail and working-precision diagnostics. They allow up to 500 digits and
100,000 terms, with a default of 10,000 terms. The Laurent jet budget is 32
including poles. All three regulator expansion methods accept a rational
`prefactor` in the regulator. The usual HPL integration limits still apply.

## Verification

Run `uv run python examples/double_box.py` to compare both methods.
The [provenance notes](upstream-source.md#multiloop-benchmarks) describe
optional whole-series and AMFlow comparisons. In the high-weight tests the
amplitude input is a projection of published data. Hypra extracts the
five-loop cusp from that projection. It does not integrate the five-loop
amplitude.

## References

- Piotr Bargieła, [arXiv:2612.37797](https://arxiv.org/abs/2612.37797),
  closed-form solutions and coincident-argument nested sums.
- Johannes M. Henn, [arXiv:1304.1806](https://arxiv.org/abs/1304.1806),
  canonical basis and differential equations.
- The accompanying derivation and implementation notes are in the
  [report](double-box.pdf).
