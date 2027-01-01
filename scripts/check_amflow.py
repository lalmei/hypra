"""Compare to published AMFlow data in Piotr Bargieła's ClosedLoop/doubleBox.wl.

Supply a local copy as the only argument. Only read the decimal rows as data.
The 20-digit reference precision limits the significance of the comparison.
"""

import argparse
import hashlib
import re
from pathlib import Path

import sympy as s

from hypra import evaluate_double_box

_DIGEST = "309f7e57efdf1c4c669e20eed0c210897365fbbb4887d17463e4bfab8ba09165"
_ROW = re.compile(r"\{(\d+)/1000, (-?\d+)/1000, \{([^{}]+)\}\}")


def grid(path):
    with path.open("rb") as file:
        raw = file.read(92706)
    if hashlib.sha256(raw).hexdigest() != _DIGEST:
        raise ValueError("Expected the pinned ClosedLoop grid described in docs/upstream-source.md")
    data = raw.decode("ascii").split("amfGrid = ", 1)[1].split(";", 1)[0]
    for x_num, eps_num, row in _ROW.findall(data):
        e = s.Rational(int(eps_num), 1000)
        if abs(e) > s.Rational(1, 4):
            continue
        values = row.split(", ")
        if len(values) != 8 or any(not re.fullmatch(r"-?\d+\.\d+`20\.", v) for v in values):
            raise ValueError("Malformed AMFlow value")
        yield s.Rational(int(x_num), 1000), e, [s.Float(v.split("`")[0], 20) for v in values]


def check(path):
    errors = []
    for x, e, values in grid(path):
        # AMFlow uses +q^2 and omits exp(gamma_E epsilon) on each loop.
        factors = (
            -(e**2) * x,
            -(e**2),
            -(e**3),
            -(e**2),
            -(e**3) * x,
            -(e**4) * (1 + x),
            -(e**4) * x,
            -(e**4),
        )
        norm = s.exp(2 * e * s.EulerGamma).evalf(32)
        computed = evaluate_double_box(x, e, dps=25)
        for i, (value, factor, raw) in enumerate(zip(computed, factors, values, strict=True), 1):
            error = abs(value / (norm * factor * raw) - 1)
            if not error < s.Rational(1, 10**16):
                raise ValueError(f"Relative error {error} for f{i} at x={x}, epsilon={e}")
            errors.append(error)
    if len(errors) != 264:
        raise ValueError("Expected 33 points and eight masters")
    print(f"{len(errors)} values matched, largest relative discrepancy {max(errors).evalf(3)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    check(parser.parse_args().file)
