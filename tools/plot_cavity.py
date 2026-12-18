#!/usr/bin/env python3
"""Figures of the lid-driven cavity example (examples/incompressible/lid_driven_cavity).

Run the example first, then:

  python3 tools/plot_cavity.py [examples/incompressible/lid_driven_cavity]

Writes cavity_flow.png (speed and streamlines) and cavity_centerlines.png
(centre-line velocities against Ghia, Ghia & Shin 1982, Re = 100) into the
example folder and prints the largest deviation from the reference.
"""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
from vtu_reader import read_vtu  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Ghia, Ghia & Shin (1982), Re = 100: u on x = 0.5 and v on y = 0.5.
GHIA_U = [(1.0, 1.0), (0.9766, 0.84123), (0.9688, 0.78871), (0.9609, 0.73722), (0.9531, 0.68717),
          (0.8516, 0.23151), (0.7344, 0.00332), (0.6172, -0.13641), (0.5, -0.20581), (0.4531, -0.2109),
          (0.2813, -0.15662), (0.1719, -0.1015), (0.1016, -0.06434), (0.0703, -0.04775), (0.0625, -0.04192),
          (0.0547, -0.03717), (0.0, 0.0)]
GHIA_V = [(1.0, 0.0), (0.9688, -0.05906), (0.9609, -0.07391), (0.9531, -0.08864), (0.9453, -0.10313),
          (0.9063, -0.16914), (0.8594, -0.22445), (0.8047, -0.24533), (0.5, 0.05454), (0.2344, 0.17527),
          (0.2266, 0.17507), (0.1563, 0.16077), (0.0938, 0.12317), (0.0781, 0.1089), (0.0703, 0.10091),
          (0.0625, 0.09233), (0.0, 0.0)]


def last_snapshot(out):
    """Path and time of the last snapshot listed in run.pvd."""
    sets = ET.parse(out / "run.pvd").getroot().iter("DataSet")
    last = list(sets)[-1]
    return out / last.get("file"), float(last.get("timestep"))


def cell_grid(points, polygons, velocity):
    """Cell-centre coordinates and velocity components as (ny, nx) arrays (regular grid)."""
    pts = np.array(points)
    centres = np.array([pts[p].mean(axis=0) for p in polygons])
    xs, ys = np.unique(centres[:, 0].round(12)), np.unique(centres[:, 1].round(12))
    u = np.full((len(ys), len(xs)), np.nan)
    v = np.full_like(u, np.nan)
    ix = np.searchsorted(xs, centres[:, 0].round(12))
    iy = np.searchsorted(ys, centres[:, 1].round(12))
    vel = np.array(velocity)
    u[iy, ix], v[iy, ix] = vel[:, 0], vel[:, 1]
    return xs, ys, u, v


def main():
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else TOOLS.parent / "examples/incompressible/lid_driven_cavity"
    snapshot, time = last_snapshot(folder / "out")
    points, polygons, fields = read_vtu(snapshot)
    xs, ys, u, v = cell_grid(points, polygons, fields["velocity"])
    n = len(xs)

    # Centre lines: linear interpolation between the two middle columns / rows,
    # plus the wall values (no-slip walls, moving lid at y = 1).
    u_mid = np.interp(0.5, xs, np.arange(n))
    j0 = int(u_mid)
    u_line = u[:, j0] + (u_mid - j0) * (u[:, j0 + 1] - u[:, j0])
    i0 = int(np.interp(0.5, ys, np.arange(len(ys))))
    w = np.interp(0.5, ys, np.arange(len(ys))) - i0
    v_line = v[i0, :] + w * (v[i0 + 1, :] - v[i0, :])
    y_line, u_line = np.r_[0.0, ys, 1.0], np.r_[0.0, u_line, 1.0]
    x_line, v_line = np.r_[0.0, xs, 1.0], np.r_[0.0, v_line, 0.0]
    dev = max(max(abs(np.interp(y, y_line, u_line) - g) for y, g in GHIA_U),
              max(abs(np.interp(x, x_line, v_line) - g) for x, g in GHIA_V))
    print(f"{snapshot.name}: t = {time:g}, {n} x {len(ys)} cells, largest deviation from Ghia {dev:.4f}")

    fig, ax = plt.subplots(figsize=(6.2, 5.2), dpi=100)
    speed = np.hypot(u, v)
    im = ax.pcolormesh(np.r_[0, 0.5 * (xs[1:] + xs[:-1]), 1], np.r_[0, 0.5 * (ys[1:] + ys[:-1]), 1], speed,
                       cmap="viridis", shading="flat")
    ax.streamplot(xs, ys, u, v, color="white", linewidth=0.7, density=1.6, arrowsize=0.8)
    fig.colorbar(im, ax=ax, label="speed |u|")
    ax.set_aspect("equal")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(f"Lid-driven cavity, Re = 100, {n} x {len(ys)} cells, t = {time:g}")
    fig.tight_layout()
    fig.savefig(folder / "cavity_flow.png")
    plt.close(fig)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.4), dpi=100)
    a1.plot(u_line, y_line, "-", color="#1f77b4", label="VoluFlux")
    a1.plot([g for _, g in GHIA_U], [y for y, _ in GHIA_U], "o", mfc="none", color="black", label="Ghia et al.")
    a1.set_xlabel("u on x = 0.5")
    a1.set_ylabel("y")
    a2.plot(x_line, v_line, "-", color="#1f77b4", label="VoluFlux")
    a2.plot([x for x, _ in GHIA_V], [g for _, g in GHIA_V], "o", mfc="none", color="black", label="Ghia et al.")
    a2.set_xlabel("x")
    a2.set_ylabel("v on y = 0.5")
    for a in (a1, a2):
        a.grid(alpha=0.3)
        a.legend()
    fig.suptitle(f"Centre-line velocities, largest deviation from Ghia et al. {dev:.3f}")
    fig.tight_layout()
    fig.savefig(folder / "cavity_centerlines.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
