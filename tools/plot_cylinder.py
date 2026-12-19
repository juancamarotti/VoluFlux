#!/usr/bin/env python3
"""Forces and figures of the cylinder example (examples/incompressible/cylinder_wake).

Run the two configs first, then:

  python3 tools/plot_cylinder.py            # both cases, figures into the example folder
  python3 tools/plot_cylinder.py --csv out/diagnostics.csv --mean-velocity 1.0

Prints drag and lift coefficients and, for periodic shedding, the Strouhal
number, next to the reference intervals of Schäfer & Turek (1996).
"""
import argparse
import csv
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
from matplotlib.collections import PolyCollection  # noqa: E402

DIAMETER, DENSITY = 0.1, 1.0


def coefficients(path, mean_velocity):
    """Time, drag and lift coefficient of every step after the initial state."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))[1:]
    col = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    scale = 2.0 / (DENSITY * mean_velocity**2 * DIAMETER)
    return (col["time"], scale * (col["pressure_force_x"] + col["viscous_force_x"]),
            scale * (col["pressure_force_y"] + col["viscous_force_y"]))


def shedding(t, cl, mean_velocity, start):
    """Strouhal number and number of periods from upward mean crossings after `start`."""
    k = t > start
    t, y = t[k], cl[k] - 0.5 * (cl[k].max() + cl[k].min())
    i = np.where((y[:-1] < 0) & (y[1:] >= 0))[0]
    if len(i) < 3:
        return None, len(i)
    cross = t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i])
    return DIAMETER * (len(cross) - 1) / (cross[-1] - cross[0]) / mean_velocity, len(cross) - 1


def report(name, path, mean_velocity):
    t, cd, cl = coefficients(path, mean_velocity)
    start = 0.75 * t[-1]
    k = t > start
    print(f"{name}: t = {t[-1]:g}, last quarter: Cd {cd[k].min():.4f} .. {cd[k].max():.4f}, "
          f"Cl {cl[k].min():.4f} .. {cl[k].max():.4f}")
    st, periods = shedding(t, cl, mean_velocity, start)
    if st and cl[k].max() - cl[k].min() > 0.1:
        print(f"  Strouhal number {st:.4f} over {periods} periods")
    return t, cd, cl


def flow_figure(out, target, title):
    """Speed and vorticity of the last snapshot."""
    last = list(ET.parse(out / "run.pvd").getroot().iter("DataSet"))[-1]
    points, polygons, fields = read_vtu(out / last.get("file"))
    pts = np.array(points)
    polys = [pts[p] for p in polygons]
    centres = np.array([p.mean(axis=0) for p in polys])
    vel = np.array(fields["velocity"])[:, :2]
    h = np.sqrt(np.median([abs(np.dot(p[:, 0], np.roll(p[:, 1], -1)) - np.dot(p[:, 1], np.roll(p[:, 0], -1))) / 2
                           for p in polys[:500]]))
    # Central-difference vorticity on regular cells (blank next to the cylinder and walls).
    index = {tuple(np.floor(c / h).astype(int)): i for i, c in enumerate(centres) if fields["cell_kind"][i] == 0}
    vort = np.full(len(polys), np.nan)
    for (i, j), c in index.items():
        e, w, n, s = (index.get(q) for q in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)))
        if None not in (e, w, n, s):
            vort[c] = (vel[e, 1] - vel[w, 1] - vel[n, 0] + vel[s, 0]) / (2 * h)
    speed = np.hypot(vel[:, 0], vel[:, 1])
    lim = 0.35 * np.nanmax(np.abs(vort))
    fig, axes = plt.subplots(2, 1, figsize=(11, 5.2), dpi=100)
    for ax, values, cmap, label, rng in ((axes[0], speed, "viridis", "speed |u|", (0, speed.max())),
                                         (axes[1], vort, "RdBu_r", "vorticity", (-lim, lim))):
        pc = PolyCollection(polys, array=np.ma.masked_invalid(values), cmap=cmap, edgecolors="face", linewidths=0.2)
        pc.set_clim(*rng)
        ax.add_collection(pc)
        ax.set_xlim(0, 2.2)
        ax.set_ylim(0, 0.41)
        ax.set_aspect("equal")
        ax.set_ylabel("y")
        fig.colorbar(pc, ax=ax, label=label, fraction=0.012, pad=0.01)
    axes[0].set_title(f"{title}, t = {float(last.get('timestep')):g}")
    axes[1].set_xlabel("x")
    fig.tight_layout()
    fig.savefig(target)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--mean-velocity", type=float, default=1.0)
    args = parser.parse_args()
    if args.csv:
        report(str(args.csv), args.csv, args.mean_velocity)
        return
    folder = TOOLS.parent / "examples/incompressible/cylinder_wake"
    print("reference Re = 20: Cd 5.57 .. 5.59, Cl 0.0104 .. 0.0110\n"
          "reference Re = 100: max Cd 3.22 .. 3.24, max Cl 0.99 .. 1.01, Strouhal 0.295 .. 0.305")
    report("Re = 20", folder / "out_re20/diagnostics.csv", 0.2)
    flow_figure(folder / "out_re20", folder / "cylinder_re20.png", "Cylinder in a channel, Re = 20")
    t, cd, cl = report("Re = 100", folder / "out_re100/diagnostics.csv", 1.0)
    flow_figure(folder / "out_re100", folder / "cylinder_re100.png", "Cylinder in a channel, Re = 100")
    fig, (a, b) = plt.subplots(2, 1, figsize=(9, 5), dpi=100, sharex=True)
    k = t > 0.5  # skip the impulsive start
    a.plot(t[k], cd[k], color="#1f77b4")
    a.axhspan(3.22, 3.24, color="#d62728", alpha=0.35, label="reference maximum")
    a.set_ylabel("drag coefficient")
    b.plot(t[k], cl[k], color="#1f77b4")
    b.axhspan(0.99, 1.01, color="#d62728", alpha=0.35, label="reference maximum")
    b.set_ylabel("lift coefficient")
    b.set_xlabel("time")
    for ax in (a, b):
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left")
    fig.suptitle("Re = 100: force coefficients")
    fig.tight_layout()
    fig.savefig(folder / "cylinder_forces.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
