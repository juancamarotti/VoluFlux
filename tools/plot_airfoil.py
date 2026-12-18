#!/usr/bin/env python3
"""Plot an airfoil run of cfd_playground: fields, surface Cp and force history.

The chord is taken from the solid polygon in the config (leading edge = smallest
x, chord direction along x, as written by naca_airfoil.py with --angle 0); the
angle of attack comes from the initial velocity. Lift and drag are the solid
force (diagnostics.csv) rotated into the free-stream axes and divided by
0.5 rho U^2 c.

usage: plot_airfoil.py examples/compressible/naca0012/naca0012.json [--out figure.png]
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vtu_reader import read_vtu  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config")
    parser.add_argument("--out", help="output PNG (default: <output directory>/airfoil.png)")
    parser.add_argument("--dpi", type=int, default=130, help="resolution of the PNG (default 130)")
    args = parser.parse_args()

    cfg_path = Path(args.config).resolve()
    cfg = json.loads(cfg_path.read_text())
    run = (cfg_path.parent / cfg["output"]["directory"]).resolve()
    gamma = cfg.get("gas", {}).get("gamma", 1.4)
    ini = cfg["initial"]
    rho0, (u0, v0), p0 = ini["rho"], ini["velocity"], ini["pressure"]
    speed = math.hypot(u0, v0)
    alpha = math.atan2(v0, u0)
    q = 0.5 * rho0 * speed**2
    verts = cfg["geometry"]["vertices"]
    x_le = min(v[0] for v in verts)
    y_le = next(v[1] for v in verts if v[0] == x_le)
    chord_cut = max(v[0] for v in verts) - x_le
    mach = speed / math.sqrt(gamma * p0 / rho0)

    snaps = sorted(run.glob("snapshot_*.vtu"))
    points, polys, f = read_vtu(snaps[-1])
    coords = [[points[k][:2] for k in poly] for poly in polys]
    vel = f["velocity"]
    local_mach = [math.hypot(v[0], v[1]) / math.sqrt(gamma * p / r)
                  for v, p, r in zip(vel, f["pressure"], f["density"])]
    cp = [(p - p0) / q for p in f["pressure"]]

    rows = list(csv.DictReader(open(run / "diagnostics.csv")))
    t = [float(r["time"]) for r in rows]
    fx = [float(r["force_x"]) for r in rows]
    fy = [float(r["force_y"]) for r in rows]
    cl = [(-a * math.sin(alpha) + b * math.cos(alpha)) / q for a, b in zip(fx, fy)]
    cd = [(a * math.cos(alpha) + b * math.sin(alpha)) / q for a, b in zip(fx, fy)]

    fig = plt.figure(figsize=(13, 9.5))
    view = (x_le - 0.35, x_le + chord_cut + 0.45, y_le - 0.4, y_le + 0.4)

    def field(ax, values, label, cmap, edges=False, window=view):
        pc = PolyCollection(coords, array=values, cmap=cmap, edgecolors="k" if edges else "face",
                            linewidths=0.25 if edges else 0.0)
        ax.add_collection(pc)
        ax.fill([v[0] for v in verts], [v[1] for v in verts], color="0.6")
        ax.set_xlim(window[0], window[1])
        ax.set_ylim(window[2], window[3])
        ax.set_aspect("equal")
        fig.colorbar(pc, ax=ax, label=label, shrink=0.8)

    ax = fig.add_subplot(3, 2, 1)
    field(ax, cp, "Cp", "RdBu_r")
    ax.set_title(f"Pressure coefficient, t = {t[-1]:g}")
    ax = fig.add_subplot(3, 2, 2)
    field(ax, local_mach, "Mach", "viridis")
    ax.set_title(f"Local Mach number (free stream {mach:.2f}, α = {math.degrees(alpha):.1f}°)")

    ax = fig.add_subplot(3, 2, 3)
    kappa_cells = [k for k, kind in enumerate(f["cell_kind"]) if kind == 1]
    field(ax, f["fluid_fraction"], "cell area / square area", "magma", edges=True,
          window=(x_le - 0.06, x_le + 0.14, y_le - 0.06, y_le + 0.06))
    ax.set_title("Mesh at the leading edge (merged cells have fraction > 1)")
    ax = fig.add_subplot(3, 2, 4)
    field(ax, f["fluid_fraction"], "cell area / square area", "magma", edges=True,
          window=(x_le + chord_cut - 0.12, x_le + chord_cut + 0.08, y_le - 0.06, y_le + 0.06))
    ax.set_title("Mesh at the blunt trailing edge")

    ax = fig.add_subplot(3, 2, 5)
    centroids = [(sum(p[0] for p in c) / len(c), sum(p[1] for p in c) / len(c)) for c in coords]
    for upper, style, name in ((True, "o", "upper"), (False, "s", "lower")):
        pts = sorted(((centroids[k][0] - x_le), cp[k]) for k in kappa_cells
                     if (centroids[k][1] > y_le) == upper)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], style, ms=3, label=name + " surface")
    ax.invert_yaxis()
    ax.set_xlabel("x / c")
    ax.set_ylabel("Cp (cut-cell average)")
    ax.set_title("Surface pressure coefficient")
    ax.grid(alpha=0.3)
    ax.legend()

    ax = fig.add_subplot(3, 2, 6)
    ax.plot(t, cl, label="Cl")
    ax.plot(t, cd, label="Cd")
    ax.set_xlabel("time")
    ax.set_ylim(min(0.0, min(cd)), max(cl[len(cl) // 10:]) * 1.4)
    ax.set_title(f"Force coefficients (final Cl = {cl[-1]:.3f}, Cd = {cd[-1]:.3f})")
    ax.grid(alpha=0.3)
    ax.legend()

    fig.tight_layout()
    out = Path(args.out) if args.out else run / "airfoil.png"
    fig.savefig(out, dpi=args.dpi)
    print(f"wrote {out}; final Cl = {cl[-1]:.4f}, Cd = {cd[-1]:.4f}")


if __name__ == "__main__":
    main()
