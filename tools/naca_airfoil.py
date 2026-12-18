#!/usr/bin/env python3
"""Generate a NACA 4-digit airfoil polygon for cfd_playground.

The cut-cell builder needs a simple polygon and rejects grid squares that the
solid splits into separate fluid pieces, so a sharp trailing edge cannot be
resolved: the profile is truncated at x = cut * chord and closed with a
straight base (blunt trailing edge). Keep the base at least ~2 cells thick.

Points use cosine spacing (dense near the leading edge). The polygon is
counterclockwise: upper surface from the trailing edge to the leading edge,
then the lower surface back.

examples:
  naca_airfoil.py --digits 0012 --cut 0.9 --leading-edge 0.8 0.75
  naca_airfoil.py --digits 2412 --cut 0.9 --leading-edge 0.8 0.75 --into examples/compressible/naca0012/naca0012.json
"""

import argparse
import json
import math
import sys


def naca4(digits, chord, cut, n, leading_edge, angle_deg):
    """Vertices of a truncated NACA 4-digit profile, rotated nose-up by angle_deg about the leading edge."""
    if len(digits) != 4 or not digits.isdigit():
        raise ValueError("--digits must have four digits, e.g. 0012 or 2412")
    m, p, t = int(digits[0]) / 100, int(digits[1]) / 10, int(digits[2:]) / 100
    if t <= 0:
        raise ValueError("thickness must be positive")

    def surface(x):
        yt = 5 * t * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)
        if m > 0 and p > 0:
            if x < p:
                yc, dyc = m / p**2 * (2 * p * x - x**2), 2 * m / p**2 * (p - x)
            else:
                yc, dyc = m / (1 - p)**2 * (1 - 2 * p + 2 * p * x - x**2), 2 * m / (1 - p)**2 * (p - x)
        else:
            yc, dyc = 0.0, 0.0
        th = math.atan(dyc)
        return (x - yt * math.sin(th), yc + yt * math.cos(th)), (x + yt * math.sin(th), yc - yt * math.cos(th))

    xs = [cut * 0.5 * (1 - math.cos(math.pi * i / n)) for i in range(n + 1)]
    upper = [surface(x)[0] for x in xs]
    lower = [surface(x)[1] for x in xs]
    ring = upper[::-1] + lower[1:]  # TE(upper) -> LE -> TE(lower); the base closes the ring
    a = -math.radians(angle_deg)  # nose-up rotation is clockwise for flow in +x
    ca, sa = math.cos(a), math.sin(a)
    x0, y0 = leading_edge
    return [[round(x0 + chord * (ca * x - sa * y), 12), round(y0 + chord * (sa * x + ca * y), 12)] for x, y in ring]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--digits", default="0012", help="NACA 4-digit code (default 0012)")
    parser.add_argument("--chord", type=float, default=1.0)
    parser.add_argument("--cut", type=float, default=0.9, help="truncate at this fraction of the chord")
    parser.add_argument("--points", type=int, default=60, help="points per surface (default 60)")
    parser.add_argument("--leading-edge", type=float, nargs=2, default=[0.8, 0.75], metavar=("X", "Y"))
    parser.add_argument("--angle", type=float, default=0.0,
                        help="rotate the geometry nose-up by this many degrees (alternatively tilt the inflow)")
    parser.add_argument("--into", help="write the polygon into the 'geometry' entry of this config file")
    args = parser.parse_args()
    if not 0.1 < args.cut <= 1.0:
        sys.exit("--cut must be in (0.1, 1]")

    vertices = naca4(args.digits, args.chord, args.cut, args.points, args.leading_edge, args.angle)
    ys = [v[1] for v in vertices]
    base = abs(vertices[0][1] - vertices[-1][1]) if args.angle == 0 else math.dist(vertices[0], vertices[-1])
    print(f"NACA {args.digits}: {len(vertices)} vertices, max thickness {max(ys) - min(ys):.4f}, "
          f"trailing-edge base {base:.4f}", file=sys.stderr)
    geometry = {"type": "polygon", "vertices": vertices}
    if args.into:
        with open(args.into) as fh:
            config = json.load(fh)
        config["geometry"] = geometry
        with open(args.into, "w") as fh:
            json.dump(config, fh, indent=2)
            fh.write("\n")
        print(f"updated {args.into}", file=sys.stderr)
    else:
        json.dump(geometry, sys.stdout)
        print()


if __name__ == "__main__":
    main()
