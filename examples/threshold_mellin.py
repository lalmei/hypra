"""Run with uv run python examples/threshold_mellin.py."""

import sympy as s

from hypra import expand_endpoint_distribution, mellin_moment


def main():
    eps, z = s.symbols("eps z", real=True)
    threshold = expand_endpoint_distribution(
        (1 + z**2) * (1 - z) ** (-1 - 2 * eps), z, eps, through=1
    )
    print("First Mellin moment:", mellin_moment(threshold, z, 1).expression)


if __name__ == "__main__":
    main()
