"""Grid lines of a config, computed the same way as in the solver (cfd/fv/stretched_axis.hpp)."""

import math

import numpy as np


def is_stretched(mesh):
    return "x" in mesh


def grid_lines(mesh):
    """Coordinates of the vertical and of the horizontal grid lines."""
    if is_stretched(mesh):
        return stretched_lines(mesh["x"]), stretched_lines(mesh["y"])
    x0, y0 = mesh["origin"]
    return x0 + mesh["dx"] * np.arange(mesh["nx"] + 1), y0 + mesh["dy"] * np.arange(mesh["ny"] + 1)


def stretched_lines(axis):
    """Lines at most `size` apart in the fine places, growing by the factor `growth` away from them.

    Raises ValueError with a message for the user.
    """
    start, end, size, fine = axis["from"], axis["to"], axis["size"], axis.get("fine", [])
    growth, largest = axis.get("growth", 1.1), axis.get("max_size", axis["size"])
    if end <= start:
        raise ValueError("the end must be greater than the start")
    if size <= 0:
        raise ValueError("the smallest square must be positive")
    if fine and growth <= 1:
        raise ValueError("the growth must be greater than 1")
    if fine and largest < size:
        raise ValueError("the largest square must not be smaller than the smallest")
    if any(not start <= a <= b <= end for a, b in fine):
        raise ValueError("a fine place is outside the domain")
    if not fine:
        slope, lowest = 0.0, size
    else:
        slope = math.log(growth)
        lowest = size * slope / (growth - 1)
    if (end - start) / lowest > 1e6 and not fine:
        raise ValueError("more than a million squares")

    def spacing(x):
        distance = min((max(a - x, x - b, 0.0) for a, b in fine), default=0.0)
        return min(largest, lowest + slope * distance) if fine else size

    # The spacing is linear between these points.
    knots = {start, end}
    if fine:
        reach = (largest - lowest) / slope
        for a, b in fine:
            knots |= {a, b, a - reach, b + reach}
            knots |= {0.5 * (b + c) for c, _ in fine if c > b}
    knots = [x for x in sorted(knots) if start <= x <= end]
    knots = [x for k, x in enumerate(knots) if k == 0 or x - knots[k - 1] > 1e-13 * (end - start)]
    squares = [0.0]  # number of squares up to each knot
    for a, b in zip(knots, knots[1:]):
        h0, h1 = spacing(a), spacing(b)
        same = abs(h1 - h0) <= 1e-12 * h0
        squares.append(squares[-1] + ((b - a) / h0 if same else (b - a) * math.log(h1 / h0) / (h1 - h0)))
    if squares[-1] > 1e6:
        raise ValueError("more than a million squares")
    count = max(1, math.ceil(squares[-1] * (1 - 1e-12)))
    lines = [start]
    piece = 0
    for i in range(1, count):
        s = squares[-1] * i / count
        while piece + 2 < len(knots) and s > squares[piece + 1]:
            piece += 1
        a, b, s = knots[piece], knots[piece + 1], s - squares[piece]
        h0, h1 = spacing(a), spacing(b)
        k = (h1 - h0) / (b - a)
        lines.append(a + (s * h0 if abs(h1 - h0) <= 1e-12 * h0 else h0 * math.expm1(k * s) / k))
    return np.array([*lines, end])
