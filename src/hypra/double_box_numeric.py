"""Direct finite-regulator evaluation of Bargieła, arXiv:2612.37797v1.

This is a second route independent of the canonical expansion. Use the real
Euclidean representations of (6), (10) and (18), including both cut constants.
"""

from dataclasses import replace
from functools import lru_cache

import mpmath as mp
import sympy as s

from .errors import UnsupportedExpressionError
from .native.nested import kampe_de_feriet, srivastava


def _kernels(e, z, w):
    """Five K and one S in printed order, z=x/(1+x), w=1/(1+x)."""
    a, d = (1, 1 + e), (2 + 2 * e, 1 - e)
    return (
        kampe_de_feriet(a, d, (1 + 2 * e, -e), (1 + e,), z),
        kampe_de_feriet(a, d, (1 + 2 * e, 1 + 2 * e, -e), (2 + 2 * e, 1 + e), z),
        kampe_de_feriet(a, d, (1 + 2 * e, -e), (2 + 2 * e,), z),
        srivastava(
            (2, 2 + e),
            (3 + 2 * e, 3 + 2 * e),
            (1, 2 + 2 * e, 2 + 2 * e),
            (2, 2 + e),
            (1, 1 + e, 1 + 2 * e),
            (2 + e, 2 + 2 * e),
            w,
        ),
        kampe_de_feriet((1, 1 - e), (2 + e, 2 + e), (1 + e, 1 + e), (1 - e,), w),
        kampe_de_feriet((1 - 2 * e, 1 - e), (2, 2), (1, 1, 1), (1 - 2 * e, 1 - e), w),
    )


@lru_cache(maxsize=16)
def _constants(regulator, digits):
    """The two integration constants in Eq. (18), independent of kinematics."""
    ctx = mp.mp.clone()
    ctx.dps = digits
    e = ctx.mpf(regulator)
    a, b, c = (ctx.gamma(1 + i * e) for i in (1, 2, 3))
    u, v, h = (ctx.gamma(1 - i * e) for i in (1, 2, 3))
    p, q = 1 + 2 * e, 1 + 3 * e
    cot = ctx.pi * e * ctx.cot(2 * ctx.pi * e)
    f = ctx.hyper([-e, 1 + e, p], [1, 2 + 2 * e], 1)
    g = ctx.hyper([-e, 1 + e, 1 + e], [1 - e, 2 + 2 * e], 1)
    j = ctx.hyper([1, 1, -2 * e], [1 - 2 * e, 2 + e], 1)
    k = ctx.hyper([1, 1, 2 + 2 * e, 2 + 2 * e], [2, 2 + e, 3 + 3 * e], 1)
    delta = ctx.digamma(1 + e) - ctx.digamma(2 + 3 * e) + p**2 * k / ((1 + e) * (2 + 3 * e))
    tau1 = (
        a * u * c * h
        - 3 * b**2 * v**2 / 2
        + 12 * e * cot * delta
        + 3 * q * b * v**3 * c * f / (4 * p * u)
        + 27 * q * a**3 * v**3 * g / (4 * p * c * h**2)
        - 6 * cot * q * c * j / ((1 + e) * a * b)
    )
    tau2 = (
        2
        * e
        * h
        / q
        * (
            4 * a**4 * u**2 * h / (3 * b * v**3)
            - 2 * a**3 * u * b / (c * v)
            - e * a * b**2 * delta / (u * c)
            + q * a**3 * f / p
            - 2 * cot * q * j / ((1 + e) * u * v)
        )
    )
    return tau1, tau2


def _nested_pair(kernel, ctx):
    # theta F = a (F(a+1) - F(a)), including coincident arguments.
    upper, lower = kernel.levels[0]
    raised = ((upper[0] + 1, upper[1]), lower)
    shifted = replace(kernel, levels=(raised, *kernel.levels[1:]))
    value = ctx.mpf(kernel.evaluate(dps=ctx.dps).value)
    other = ctx.mpf(shifted.evaluate(dps=ctx.dps).value)
    return value, ctx.mpf(upper[0]) * (other - value)


def evaluate_double_box(
    x: s.Rational | int, epsilon: s.Rational, *, dps: int = 30
) -> tuple[s.Float, ...]:
    """Compute all eight canonical masters at a finite real regulator.

    Requires exact rational 1/32 <= x <= 32, 10^-30 <= |epsilon| <= 1/4,
    and 10..80 requested decimal digits. Uses mpmath for Gamma and univariate
    functions. Working precision includes guard digits for Eq. (9). The result
    is a numerical approximation, without certified floating-point error.
    """
    if type(x) is int:
        x = s.Integer(x)
    if not isinstance(x, s.Rational) or not s.Rational(1, 32) <= x <= 32:
        raise UnsupportedExpressionError("Require exact rational 1/32 <= x <= 32")
    if not isinstance(epsilon, s.Rational) or not s.Rational(1, 10**30) <= abs(
        epsilon
    ) <= s.Rational(1, 4):
        raise UnsupportedExpressionError("Require exact rational 1e-30 <= |epsilon| <= 1/4")
    if type(dps) is not int or not 10 <= dps <= 80:
        raise ValueError("dps must be an integer from 10 through 80")
    ctx = mp.mp.clone()
    ctx.dps = dps + 12 + int(ctx.ceil(-ctx.log10(abs(ctx.mpf(epsilon)))))
    e = ctx.mpf(epsilon)
    kernels = _kernels(epsilon, x / (1 + x), 1 / (1 + x))
    X = ctx.mpf(x)
    z, w = X / (1 + X), 1 / (1 + X)
    r, t = X ** (-2 * e), (1 + X) ** e
    a, b, c = (ctx.gamma(1 + i * e) for i in (1, 2, 3))
    u, v, h = (ctx.gamma(1 - i * e) for i in (1, 2, 3))
    norm = ctx.exp(2 * ctx.euler * e) * u**3 * b / h
    p, q = 1 + 2 * e, 1 + 3 * e
    cot = ctx.pi * e * ctx.cot(2 * ctx.pi * e)
    ratio = a * u * b * v / (c * h)
    gauss = ctx.hyp2f1
    f1, f2, f3, f4 = r, ctx.one, -a * v / (4 * u), -(a**2) * u * h / (b * v**2)
    f5 = (
        3 * e * f3 * z * gauss(1, 1 + e, 2 + 2 * e, z) / p
        - 3 * e * r * w * gauss(1, 1 + e, 2 + e, w) / (2 * (1 + e))
        + 9 * ratio * r * t / 4
    )
    f6 = (gauss(1, 2 * e, p, z) + r * gauss(1, 2 * e, p, w)) / 4 - cot * r * t**2

    tau1, tau2 = _constants(epsilon, ctx.dps)
    f7 = theta = ctx.zero
    for coefficient, power, first, second, lower in (
        (tau1, -2 * e, -2 * e, -e, -3 * e),
        (tau2, 1 + e, 1 + e, p, 2 + 3 * e),
    ):
        value = gauss(first, second, lower, z)
        dz = first * second / lower * gauss(first + 1, second + 1, lower + 1, z)
        f7 += coefficient * z**power * value
        theta += coefficient * z**power * w * (power * value + z * dz)

    # multiplier, theta_x log(multiplier), theta_x log(argument)
    terms = (
        (4 * e * f4 * z / p, w, w),
        (6 * e * q * z / p**2, w, w),
        (12 * e * q * z * f3 / p**2, w, w),
        (3 * e**3 * q * r * w**2 / (2 * (1 + e) ** 3 * p), -2 * e - 2 * z, -z),
        (-9 * e * q * ratio * r * t * w / (1 + e) ** 2, -2 * e + (e - 1) * z, -z),
        (12 * e * q * cot * r * t**2 * w, -2 * e + (2 * e - 1) * z, -z),
    )
    for kernel, (factor, exponent, chain) in zip(kernels, terms, strict=True):
        value, derivative = _nested_pair(kernel, ctx)
        f7 += factor * value
        theta += factor * (exponent * value + chain * derivative)
    f8 = (
        ((1 + X) * theta / (2 * e) + f7 + 3 * (f1 + f2) / 2 - 2 * f5 - 6 * f6) / X
        - 3 * f2 / 2
        - 3 * f3
        - f4
    )
    return tuple(s.Float(ctx.nstr(norm * f, dps), dps) for f in (f1, f2, f3, f4, f5, f6, f7, f8))
