#!/usr/bin/env python3
"""Render one cell field of a cfd_playground .vtu snapshot to an image (needs matplotlib).

usage: plot_vtu.py FILE.vtu OUTPUT.png [--field pressure] [--edges]
Vector fields (velocity) are shown as magnitude.
"""

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vtu_reader import read_vtu  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file")
    parser.add_argument("output")
    parser.add_argument("--field", default="pressure")
    parser.add_argument("--edges", action="store_true", help="draw cell edges")
    args = parser.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    points, polygons, fields = read_vtu(args.file)
    if args.field not in fields:
        sys.exit(f"unknown field {args.field}; available: {', '.join(fields)}")
    values = [math.hypot(*v) if isinstance(v, tuple) else v for v in fields[args.field]]
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    width = max(xs) - min(xs)
    height = max(ys) - min(ys)
    fig, ax = plt.subplots(figsize=(10, max(2.0, 10 * height / width)))
    coll = PolyCollection([[points[i] for i in poly] for poly in polygons], array=values, cmap="viridis",
                          edgecolors="k" if args.edges else "face", linewidths=0.2)
    ax.add_collection(coll)
    ax.set_xlim(min(xs), max(xs))
    ax.set_ylim(min(ys), max(ys))
    ax.set_aspect("equal")
    ax.set_title(f"{Path(args.file).name}: {args.field}")
    fig.colorbar(coll, ax=ax, shrink=0.8)
    fig.savefig(args.output, dpi=120, bbox_inches="tight")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
