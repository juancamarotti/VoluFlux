#!/usr/bin/env python3
"""Skin friction and velocity profile of the flat plate example (examples/incompressible/flat_plate).

  python3 tools/plot_flat_plate.py                       # last snapshot of out/, figure into the example folder
  python3 tools/plot_flat_plate.py --out DIR --no-plot   # numbers only

Friction is compared with the Karman-Schoenherr correlation for the computed
momentum thickness, the profile with u+ = y+ and the log law.
"""

import argparse
import json
import xml.etree.ElementTree as ElementTree
from pathlib import Path

import numpy as np

EXAMPLE = Path(__file__).resolve().parent.parent / "examples/incompressible/flat_plate"


def read_grid(path):
    """x and y of the cell centres, heights, and u[i, j] of a snapshot without a solid."""
    piece = ElementTree.parse(path).getroot().find("UnstructuredGrid/Piece")
    array = {a.get("Name"): np.array(a.text.split(), dtype=float) for a in piece.iter("DataArray")}
    points = np.array(piece.find("Points/DataArray").text.split(), dtype=float).reshape(-1, 3)
    corners = points[array["connectivity"].astype(int)].reshape(-1, 4, 3)
    xs, ys = np.unique(corners[:, :, 0]), np.unique(corners[:, :, 1])
    u = array["velocity"].reshape(-1, 3)[:, 0].reshape(len(ys) - 1, len(xs) - 1).T
    return 0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1]), np.diff(ys), u


def schoenherr(re_theta):
    log = np.log10(re_theta)
    return 1.0 / (17.08 * log**2 + 25.11 * log + 6.012)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=EXAMPLE / "out")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    nu = json.loads((EXAMPLE / "flat_plate.json").read_text())["solver"]["viscosity"]
    x, y, height, u = read_grid(sorted(args.out.glob("snapshot_*.vtu"))[-1])

    edge = u.max(axis=1)
    inside = np.arange(len(y)) <= u.argmax(axis=1)[:, None]  # up to the velocity maximum
    profile = u / edge[:, None]
    theta = (profile * (1 - profile) * height * inside).sum(axis=1)
    cf = 2 * nu * u[:, 0] / y[0] / edge**2
    reference = schoenherr(edge * theta / nu)
    print(f"{len(x)} x {len(y)} squares")
    print("   x     Re_x      cf       Schoenherr   first y+")
    for station in (0.2, 0.5, 0.97):
        c, r, e = (np.interp(station, x, v) for v in (cf, reference, edge))
        print(f"{station:5.2f}  {station / nu:.2e}  {c:.5f}  {r:.5f} ({100 * (c / r - 1):+.1f} %)  "
              f"{y[0] * e * np.sqrt(c / 2) / nu:.2f}")
    if args.no_plot:
        return

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figure, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    far = x > 0.05
    left.plot(x[far] / nu / 1e6, 1e3 * cf[far], label="VoluFlux")
    left.plot(x[far] / nu / 1e6, 1e3 * reference[far], "k--", lw=1, label="Kármán–Schoenherr")
    left.set(xlabel="Re$_x$ / 10$^6$", ylabel="friction coefficient × 1000", ylim=(2, 5))
    i = abs(x - 0.97).argmin()
    friction_speed = edge[i] * np.sqrt(cf[i] / 2)
    right.semilogx(y * friction_speed / nu, u[i] / friction_speed, "o-", ms=3, label="VoluFlux, x = 0.97")
    low, high = np.geomspace(0.3, 12), np.geomspace(20, 3000)
    right.plot(low, low, "k--", lw=1, label="u$^+$ = y$^+$")
    right.plot(high, np.log(high) / 0.41 + 5.0, "k:", lw=1.2, label="log law")
    right.set(xlabel="y$^+$", ylabel="u$^+$", ylim=(0, 32))
    for axes in (left, right):
        axes.grid(alpha=0.3)
        axes.legend(frameon=False)
    figure.savefig(EXAMPLE / "flat_plate.png", dpi=130)


if __name__ == "__main__":
    main()
