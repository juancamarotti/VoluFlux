#!/usr/bin/env python3
"""Sanity checks on a cfd_playground .vtu snapshot.

Checks: every cell polygon is counterclockwise with positive area; the fluid
fraction is proportional to the polygon area (same background square area for
all cells, at most 1); all fields are finite; density and pressure are
positive; optionally the total fluid area. Prints a summary; exit status 1 on
failure.

usage: check_vtu.py FILE.vtu [--expect-area A] [--tol T]
"""

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vtu_reader import polygon_area, read_vtu  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file")
    parser.add_argument("--expect-area", type=float, help="expected total fluid area")
    parser.add_argument("--max-fraction", type=float, default=1.0,
                        help="largest allowed fluid fraction (above 1 with cell merging; default 1)")
    parser.add_argument("--tol", type=float, default=1e-9, help="absolute tolerance for the total area")
    args = parser.parse_args()

    points, polygons, fields = read_vtu(args.file)
    errors = []
    areas = [polygon_area(points, p) for p in polygons]
    if any(a <= 0.0 for a in areas):
        errors.append(f"{sum(a <= 0.0 for a in areas)} polygons are not counterclockwise with positive area")
    kappa = fields["fluid_fraction"]
    square = [a / k for a, k in zip(areas, kappa) if k > 0.0]
    # Merged cells cover more than one square, so their fraction may exceed 1.
    if not kappa or min(kappa) <= 0.0 or max(kappa) > args.max_fraction + 1e-12:
        errors.append(f"fluid fraction outside (0, {args.max_fraction:g}]")
    elif max(square) - min(square) > 1e-9 * max(square):
        errors.append("fluid fraction is not proportional to the polygon area")
    for name, vals in fields.items():
        flat = [x for v in vals for x in (v if isinstance(v, tuple) else (v,))]
        if not all(math.isfinite(x) for x in flat):
            errors.append(f"field {name} has non-finite values")
    compressible = "density" in fields
    if compressible and (min(fields["density"]) <= 0.0 or min(fields["pressure"]) <= 0.0):
        errors.append("non-positive density or pressure")
    total = sum(areas)
    if args.expect_area is not None and abs(total - args.expect_area) > args.tol:
        errors.append(f"total fluid area {total:.15g} differs from expected {args.expect_area:.15g}")

    cut = sum(fields["cell_kind"])
    print(f"{args.file}: {len(polygons)} cells ({cut} cut), {len(points)} points, fluid area {total:.12g}, "
          f"min fluid fraction {min(kappa):.4g}, " + (
              f"density [{min(fields['density']):.6g}, {max(fields['density']):.6g}], " if compressible else
              f"max |divergence| {max(abs(d) for d in fields['divergence']):.3g}, ") +
          f"pressure [{min(fields['pressure']):.6g}, {max(fields['pressure']):.6g}]")
    for e in errors:
        print(f"error: {e}", file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
