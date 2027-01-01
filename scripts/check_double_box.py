"""Check the scalar double box against Salvatori's arXiv:2612.47112v1 B2.

Usage: uv run python scripts/check_double_box.py /path/to/PlanarN4SYM.zip

In the ancillary convention S = x T, T = -s for Bargieła's orientation.
The numerator and seven propagator signs give B2 = x T^3 I_7. Compare
the entire Laurent series as HPL words with polynomial coefficients in
L = log T, leaving the scale and ratio symbolic.
"""

import argparse
import hashlib
import re
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import sympy as s

from hypra.double_box import double_box_integral
from hypra.hpl.algebra import shuffle_words
from hypra.symbolic import HPL, MZV

_MEMBER = "PlanarN4SYM/lower_loop/B2.m"
_SIZE = 31863
_SHA256 = "2bdb705f61c1531cba4ab72d90d311469f4fadeb05eacf8c47fc4aee451657b7"

_LOG_SCALE, _LOG_RATIO = s.symbols("L Y")
_CONSTANTS = {
    "Log[S]": _LOG_SCALE + _LOG_RATIO,
    "Log[T]": _LOG_SCALE,
    "MZV[5,3]": MZV((5, 3)),
    **{f"Zeta[{j}]": s.zeta(j) for j in (2, 3, 5, 7)},
}


def _read_reference(path):
    """Only read the pinned data member. Never extract files or run Wolfram code."""
    with ZipFile(path) as archive:
        matches = [info for info in archive.infolist() if info.filename == _MEMBER]
        if len(matches) != 1 or matches[0].file_size != _SIZE:
            raise ValueError(f"Expected one {_SIZE}-byte {_MEMBER}")
        with archive.open(matches[0]) as stream:
            data = stream.read(_SIZE + 1)
    if hashlib.sha256(data).hexdigest() != _SHA256:
        raise ValueError(f"SHA-256 mismatch for {_MEMBER}")
    return data.decode("utf-8").split("<|")[1].split("|>")[0]


def _polynomial(raw):
    """Accept only rational multiples of products of the listed constants."""
    total = s.S.Zero
    for term in raw.replace(" - ", " + -").split(" + "):
        product = -1 if term.startswith("-") else 1
        for part in term.removeprefix("-").split("*"):
            name, _, power = part.partition("^")
            if name in _CONSTANTS:
                value = _CONSTANTS[name]
            elif re.fullmatch(r"[0-9]+(?:/[0-9]+)?", name):
                numerator, _, denominator = name.partition("/")
                value = s.Rational(int(numerator), int(denominator or 1))
            else:
                raise ValueError(f"Unrecognized factor {part}")
            product *= value ** int(power or 1)
        total += product
    return s.Poly(total.expand(), _LOG_RATIO)


def _coefficient(body, x):
    terms = []
    for line in body.removesuffix("  )").strip().split(" +\n"):
        match = re.fullmatch(r"\(([^()]+)\)(?:\*G\[((?:0|-1)(?:,(?:0|-1))*),S/T\])?", line.strip())
        if not match:
            raise ValueError(f"Unrecognized term {line}")
        raw, indices = match.groups()
        word = tuple(map(int, indices.split(","))) if indices else ()
        # G and H agree on {0,-1}. Shuffle log(x)^p = p! H(0^p;x)
        # into each G to remove products without choosing a numerical point.
        for (p,), coefficient in _polynomial(raw).terms():
            for shuffled, count in shuffle_words((0,) * p, word).items():
                h = HPL(shuffled, x) if shuffled else s.S.One
                terms.append(coefficient * count * s.factorial(p) * h)
    return s.Add(*terms)


def check(path):
    blocks = _read_reference(path).split("),\n")
    x, scale = s.symbols("x T", positive=True)
    eps = s.Symbol("eps")
    result = double_box_integral(7, x, eps, through=4, scale=scale)
    ladder = (x * scale**3 * result.polynomial).xreplace({s.log(scale): _LOG_SCALE}).expand()
    for power, block in zip(range(-4, 5), blocks, strict=True):
        key, body = block.split(" -> (\n")
        if int(key) != power:
            raise ValueError(f"Expected coefficient {power}, got {key}")
        expected = _coefficient(body, x)
        difference = (ladder.coeff(eps, power) - expected).expand()
        if difference != 0:
            raise ValueError(f"Mismatch at epsilon^{power}: {difference}")
        print(f"epsilon^{power:+d}  weight {power + 4}  exact agreement")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Salvatori's PlanarN4SYM.zip")
    args = parser.parse_args()
    try:
        check(args.archive)
    except (BadZipFile, OSError, ValueError) as error:
        parser.error(str(error))
