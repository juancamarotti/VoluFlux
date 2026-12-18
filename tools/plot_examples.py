#!/usr/bin/env python3
"""Render the figures shown in examples/compressible/<name>/README.md.

Run every example first (output goes to examples/compressible/<name>/out/), then:

  python3 tools/plot_examples.py            # all examples
  python3 tools/plot_examples.py sod_shock_tube obstacle

Figures are written next to each example's README.
"""

import csv
import math
import re
import subprocess
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
EXAMPLES = TOOLS.parent / "examples" / "compressible"
sys.path.insert(0, str(TOOLS))
from vtu_reader import read_vtu  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

DPI = 100


def snapshots(name):
    """(time, file) of every snapshot listed in run.pvd."""
    out = EXAMPLES / name / "out"
    text = (out / "run.pvd").read_text()
    return [(float(t), out / f) for t, f in re.findall(r'timestep="([^"]+)" part="0" file="([^"]+)"', text)]


def diagnostics(name):
    with open(EXAMPLES / name / "out" / "diagnostics.csv") as fh:
        return list(csv.DictReader(fh))


def field_plot(ax, file, field, title, edges=False, vmin=None, vmax=None, cmap="viridis", label=None):
    """Colour the cells of a snapshot by a field (vector fields: magnitude)."""
    pts, polys, f = read_vtu(file)
    vals = [math.hypot(*v[:2]) if isinstance(v, tuple) else v for v in f[field]]
    coll = PolyCollection([[pts[i][:2] for i in p] for p in polys], array=vals, cmap=cmap,
                          edgecolors="k" if edges else "face", linewidths=0.15)
    if vmin is not None:
        coll.set_clim(vmin, vmax)
    ax.add_collection(coll)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.set_xlim(min(xs), max(xs))
    ax.set_ylim(min(ys), max(ys))
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    plt.colorbar(coll, ax=ax, shrink=0.75, label=label)


def exact_riemann(L, R, g, xi):
    """Exact solution (rho, u, p) of the 1D Riemann problem at x/t = xi (Toro, ch. 4)."""
    rl, ul, pl = L; rr, ur, pr = R
    cl, cr = math.sqrt(g*pl/rl), math.sqrt(g*pr/rr)
    def f(p, r, pk, c):
        if p > pk:
            A, B = 2/((g+1)*r), (g-1)/(g+1)*pk
            return (p-pk)*math.sqrt(A/(p+B))
        return 2*c/(g-1)*((p/pk)**((g-1)/(2*g)) - 1)
    lo, hi = 1e-10, 10*max(pl, pr)
    for _ in range(200):
        mid = 0.5*(lo+hi)
        if f(mid, rl, pl, cl) + f(mid, rr, pr, cr) + ur - ul > 0: hi = mid
        else: lo = mid
    ps = 0.5*(lo+hi); us = 0.5*(ul+ur) + 0.5*(f(ps, rr, pr, cr) - f(ps, rl, pl, cl))
    g6 = (g-1)/(g+1)
    if xi <= us:
        if ps > pl:
            s = ul - cl*math.sqrt((g+1)/(2*g)*ps/pl + (g-1)/(2*g))
            return L if xi <= s else (rl*(ps/pl+g6)/(g6*ps/pl+1), us, ps)
        head, tail = ul-cl, us - cl*(ps/pl)**((g-1)/(2*g))
        if xi <= head: return L
        if xi >= tail: return (rl*(ps/pl)**(1/g), us, ps)
        c = 2/(g+1)*(cl + (g-1)/2*(ul-xi))
        return (rl*(c/cl)**(2/(g-1)), 2/(g+1)*(cl+(g-1)/2*ul+xi), pl*(c/cl)**(2*g/(g-1)))
    if ps > pr:
        s = ur + cr*math.sqrt((g+1)/(2*g)*ps/pr + (g-1)/(2*g))
        return R if xi >= s else (rr*(ps/pr+g6)/(g6*ps/pr+1), us, ps)
    head, tail = ur+cr, us + cr*(ps/pr)**((g-1)/(2*g))
    if xi >= head: return R
    if xi <= tail: return (rr*(ps/pr)**(1/g), us, ps)
    c = 2/(g+1)*(cr - (g-1)/2*(ur-xi))
    return (rr*(c/cr)**(2/(g-1)), 2/(g+1)*(-cr+(g-1)/2*ur+xi), pr*(c/cr)**(2*g/(g-1)))



def oblique_shock_theory(mach, theta, g=1.4):
    """Weak oblique shock: (beta, p2/p1, rho2/rho1, M2) for deflection theta (radians)."""
    def deflection(b):
        return math.atan(2 / math.tan(b) * (mach**2 * math.sin(b)**2 - 1) / (mach**2 * (g + math.cos(2 * b)) + 2))
    lo, hi = math.asin(1 / mach), math.pi / 2
    for _ in range(200):  # angle of maximum deflection (ternary search)
        a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        lo, hi = (a, hi) if deflection(a) < deflection(b) else (lo, b)
    lo, hi = math.asin(1 / mach), lo
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if deflection(mid) < theta else (lo, mid)
    beta = lo
    mn = mach * math.sin(beta)
    p = 1 + 2 * g / (g + 1) * (mn**2 - 1)
    r = (g + 1) * mn**2 / ((g - 1) * mn**2 + 2)
    mn2 = math.sqrt((1 + (g - 1) / 2 * mn**2) / (g * mn**2 - (g - 1) / 2))
    return beta, p, r, mn2 / math.sin(beta - theta)


def oblique_shock():
    import json
    cfg = json.loads((EXAMPLES / "oblique_shock" / "oblique_shock.json").read_text())
    ini = cfg["initial"]
    g = cfg["gas"]["gamma"]
    rho1, p1, u1 = ini["rho"], ini["pressure"], ini["velocity"][0]
    mach = u1 / math.sqrt(g * p1 / rho1)
    (x0, y0), _, (x2, y2) = cfg["geometry"]["vertices"]
    theta = math.atan2(y2 - y0, x2 - x0)
    xc = x0 - y0 / math.tan(theta)  # where the ramp meets the bottom wall
    beta, P2, R2, M2 = oblique_shock_theory(mach, theta, g)
    t_end, file = snapshots("oblique_shock")[-1]
    pts, polys, f = read_vtu(file)
    xmax, ymax = max(p[0] for p in pts), max(p[1] for p in pts)

    fig, axes = plt.subplots(1, 2, figsize=(14, 4.2))
    mach_field = [math.hypot(*v[:2]) / math.sqrt(g * p / r) for v, p, r in zip(f["velocity"], f["pressure"], f["density"])]
    for ax, vals, label in ((axes[0], [p / p1 for p in f["pressure"]], "p / p₁"), (axes[1], mach_field, "Mach")):
        coll = PolyCollection([[pts[i][:2] for i in p] for p in polys], array=vals, cmap="viridis", edgecolors="face",
                              linewidths=0.1)
        ax.add_collection(coll)
        ax.fill([xc, xmax, xmax], [0, 0, (xmax - xc) * math.tan(theta)], color="0.6")
        xs = min(xmax, xc + ymax / math.tan(beta))
        ax.plot([xc, xs], [0, (xs - xc) * math.tan(beta)], "w--", lw=1, label=f"theory: β = {math.degrees(beta):.2f}°")
        ax.axvline(1.2, color="r", lw=0.8, ls=":")
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, ymax)
        ax.set_aspect("equal")
        plt.colorbar(coll, ax=ax, shrink=0.8, label=label)
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_title(f"pressure at t = {t_end:g} (steady); red: profile line x = 1.2", fontsize=10)
    axes[1].set_title(f"Mach number (free stream {mach:.1f}, ramp {math.degrees(theta):.0f}°)", fontsize=10)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "oblique_shock" / "oblique_shock.png", dpi=DPI)

    # Profiles along x = 1.2 against the exact piecewise-constant solution.
    x_cut = 1.2
    rows = []
    for k, p in enumerate(polys):
        xs_ = [pts[i][0] for i in p]
        if min(xs_) <= x_cut < max(xs_):
            yc = sum(pts[i][1] for i in p) / len(p)
            rows.append((yc, f["pressure"][k] / p1, f["density"][k] / rho1, mach_field[k]))
    rows.sort()
    y_ramp = (x_cut - xc) * math.tan(theta)
    y_shock = (x_cut - xc) * math.tan(beta)
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
    for ax, k, name, before, after in ((axes[0], 1, "p / p₁", 1.0, P2), (axes[1], 2, "ρ / ρ₁", 1.0, R2),
                                       (axes[2], 3, "Mach", mach, M2)):
        ax.plot([after, after, before, before], [y_ramp, y_shock, y_shock, ymax], "k-", lw=1.2, label="exact")
        ax.plot([r[k] for r in rows], [r[0] for r in rows], "o", ms=2.5, label="VoluFlux")
        ax.axhline(y_ramp, color="0.6", lw=3)
        ax.set_xlabel(name)
        ax.set_ylabel("y")
        ax.set_title(f"{name} along x = {x_cut}", fontsize=10)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "oblique_shock" / "oblique_shock_profiles.png", dpi=DPI)
    print(f"oblique_shock: theory beta = {math.degrees(beta):.3f} deg, p2/p1 = {P2:.4f}, rho2/rho1 = {R2:.4f}, "
          f"M2 = {M2:.4f}")


def cylinder_bow_shock():
    import json
    cfg = json.loads((EXAMPLES / "cylinder_bow_shock" / "cylinder_bow_shock.json").read_text())
    ff = cfg["boundaries"]["farfield"]
    g = cfg["gas"]["gamma"]
    rho1, p1, u1 = ff["rho"], ff["pressure"], ff["velocity"][0]
    mach = u1 / math.sqrt(g * p1 / rho1)
    verts = cfg["geometry"]["vertices"]
    xs_v = [v[0] for v in verts]
    cx, R = 0.5 * (min(xs_v) + max(xs_v)), 0.5 * (max(xs_v) - min(xs_v))
    # Theory: normal shock and Rayleigh pitot formula on the stagnation line,
    # Billig's (1967) correlation for the standoff distance and shock shape.
    p2 = 1 + 2 * g / (g + 1) * (mach**2 - 1)
    pitot = ((g + 1) * mach**2 / 2) ** (g / (g - 1)) * ((g + 1) / (2 * g * mach**2 - (g - 1))) ** (1 / (g - 1))
    standoff = 0.386 * math.exp(4.67 / mach**2) * R
    rc = 1.386 * math.exp(1.8 / (mach - 1) ** 0.75) * R
    mu = math.asin(1 / mach)

    def billig_x(y):
        return cx - R - standoff + rc / math.tan(mu) ** 2 * (math.sqrt(1 + (y * math.tan(mu) / rc) ** 2) - 1)

    t_end, file = snapshots("cylinder_bow_shock")[-1]
    pts, polys, f = read_vtu(file)
    xmax, ymax = max(p[0] for p in pts), max(p[1] for p in pts)
    mach_field = [math.hypot(*v[:2]) / math.sqrt(g * p / r)
                  for v, p, r in zip(f["velocity"], f["pressure"], f["density"])]
    upper = [[pts[i][:2] for i in p] for p in polys]
    lower = [[(x, -y) for x, y in c] for c in upper]  # mirror image about the symmetry plane

    fig, axes = plt.subplots(1, 2, figsize=(10, 7))
    ys = [i * ymax / 200 for i in range(201)]
    for ax, vals, label, cmap in ((axes[0], [p / p1 for p in f["pressure"]], "p / p∞", "viridis"),
                                  (axes[1], mach_field, "Mach", "magma")):
        coll = PolyCollection(upper + lower, array=vals + vals, cmap=cmap, edgecolors="face", linewidths=0.1)
        ax.add_collection(coll)
        circle = [(cx + R * math.cos(2 * math.pi * k / 200), R * math.sin(2 * math.pi * k / 200)) for k in range(200)]
        ax.fill([c[0] for c in circle], [c[1] for c in circle], color="0.6")
        bx = [billig_x(y) for y in ys]
        ax.plot(bx, ys, "w--", lw=1, label="Billig (1967) shock shape")
        ax.plot(bx, [-y for y in ys], "w--", lw=1)
        ax.axhline(0, color="w", lw=0.4, ls=":")
        ax.set_xlim(0, xmax)
        ax.set_ylim(-ymax, ymax)
        ax.set_aspect("equal")
        plt.colorbar(coll, ax=ax, shrink=0.8, label=label)
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_title(f"pressure, Mach {mach:g}, t = {t_end:g}\n(lower half mirrored)", fontsize=10)
    axes[1].set_title("Mach number: subsonic pocket\nbehind the bow shock", fontsize=10)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "cylinder_bow_shock" / "cylinder_bow_shock.png", dpi=DPI)

    # Stagnation line (bottom row of cells, next to the symmetry plane).
    row = sorted((sum(pts[i][0] for i in p) / len(p), f["pressure"][k] / p1, mach_field[k])
                 for k, p in enumerate(polys) if max(pts[i][1] for i in p) <= 0.0201 and
                 sum(pts[i][0] for i in p) / len(p) < cx)
    x_shock = cx - R - standoff
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.6))
    axes[0].plot([r[0] for r in row], [r[1] for r in row], "o", ms=2.5, label="VoluFlux")
    axes[0].plot([0, x_shock, x_shock], [1, 1, p2], "k-", lw=1.2, label=f"normal shock: p₂/p∞ = {p2:.2f}")
    axes[0].axhline(pitot, color="tab:red", ls="--", lw=1, label=f"pitot (stagnation): {pitot:.2f}")
    axes[0].set_ylabel("p / p∞")
    axes[1].plot([r[0] for r in row], [r[2] for r in row], "o", ms=2.5, label="VoluFlux")
    m2 = math.sqrt((1 + (g - 1) / 2 * mach**2) / (g * mach**2 - (g - 1) / 2))
    axes[1].plot([0, x_shock, x_shock], [mach, mach, m2], "k-", lw=1.2, label=f"normal shock: M₂ = {m2:.3f}")
    axes[1].set_ylabel("Mach")
    for ax in axes:
        ax.axvline(cx - R, color="0.6", lw=3)
        ax.axvline(x_shock, color="0.5", lw=0.6, ls=":")
        ax.set_xlabel("x (stagnation line; grey: cylinder, dotted: Billig shock position)")
        ax.legend(fontsize=8)
        ax.set_xlim(0, cx - R + 0.05)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "cylinder_bow_shock" / "cylinder_bow_shock_profiles.png", dpi=DPI)


def uniform():
    snaps = snapshots("uniform")
    fig, axes = plt.subplots(1, 2, figsize=(13, 3.6), gridspec_kw={"width_ratios": [1.4, 1]})
    field_plot(axes[0], snaps[-1][1], "velocity", f"|velocity| at t = {snaps[-1][0]:.3g}", edges=True, label="|u|")
    d = diagnostics("uniform")
    t = [float(r["time"]) for r in d]
    m0 = float(d[0]["total_mass"])
    axes[1].plot(t, [float(r["total_mass"]) - m0 for r in d], label="total mass − initial")
    axes[1].plot(t, [float(r["min_pressure"]) - 1 for r in d], "--", label="min pressure − 1")
    axes[1].plot(t, [float(r["min_density"]) - 1 for r in d], ":", label="min density − 1")
    axes[1].set_xlabel("time")
    axes[1].set_title("deviation from the initial state", fontsize=10)
    axes[1].legend(fontsize=8)
    axes[1].set_ylim(-1e-12, 1e-12)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "uniform" / "uniform.png", dpi=DPI)


def sod_shock_tube():
    snaps = snapshots("sod_shock_tube")
    t_end, file = snaps[-1]
    pts, polys, f = read_vtu(file)
    rows = []
    for k, p in enumerate(polys):
        xc = sum(pts[i][0] for i in p) / len(p)
        yc = sum(pts[i][1] for i in p) / len(p)
        if yc < 0.005:  # bottom row; both rows are identical
            rows.append((xc, f["density"][k], f["velocity"][k][0], f["pressure"][k]))
    rows.sort()
    xe = [i / 2000 for i in range(2001)]
    ex = [exact_riemann((1.0, 0.0, 1.0), (0.125, 0.0, 0.1), 1.4, (x - 0.5) / t_end) for x in xe]
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
    for ax, k, name in zip(axes, range(3), ["density", "velocity u", "pressure"]):
        ax.plot(xe, [e[k] for e in ex], "k-", lw=1.2, label="exact")
        ax.plot([r[0] for r in rows], [r[k + 1] for r in rows], "o", ms=2.2, color="tab:blue",
                label="VoluFlux (200 cells)")
        ax.set_title(f"{name} at t = {t_end:.3g}", fontsize=10)
        ax.set_xlabel("x")
    axes[0].legend(fontsize=8)
    for x, label in [(0.5 - 1.183 * t_end, "rarefaction head"), (0.5 + 0.927 * t_end, "contact"),
                     (0.5 + 1.752 * t_end, "shock")]:
        axes[0].axvline(x, color="0.7", lw=0.6)
        axes[0].text(x, 1.02, label, rotation=90, fontsize=7, va="top", ha="right")
    fig.tight_layout()
    fig.savefig(EXAMPLES / "sod_shock_tube" / "sod_shock_tube.png", dpi=DPI)

    # Space-time view: density along the tube for every snapshot.
    fig, ax = plt.subplots(figsize=(7, 3.4))
    for t, file in snaps:
        pts, polys, f = read_vtu(file)
        r = sorted((sum(pts[i][0] for i in p) / len(p), f["density"][k]) for k, p in enumerate(polys)
                   if sum(pts[i][1] for i in p) / len(p) < 0.005)
        ax.plot([a for a, _ in r], [b for _, b in r], lw=1, label=f"t = {t:.3g}")
    ax.set_xlabel("x")
    ax.set_ylabel("density")
    ax.set_title("density at every snapshot", fontsize=10)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "sod_shock_tube" / "sod_shock_tube_history.png", dpi=DPI)


def obstacle():
    snaps = snapshots("obstacle")
    pick = [snaps[1], snaps[len(snaps) // 2], snaps[-1]]
    fig, axes = plt.subplots(2, 2, figsize=(13, 6.6))
    for ax, (tt, file) in zip(axes.flat[:3], pick):
        field_plot(ax, file, "pressure", f"pressure at t = {tt:.3g}", vmin=0.72, vmax=1.42, cmap="RdBu_r", label="p")
    field_plot(axes.flat[3], snaps[-1][1], "velocity", f"|velocity| at t = {snaps[-1][0]:.3g} (cell edges shown)",
               edges=True, label="|u|")
    fig.tight_layout()
    fig.savefig(EXAMPLES / "obstacle" / "obstacle.png", dpi=DPI)

    d = diagnostics("obstacle")
    t = [float(r["time"]) for r in d]
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.2))
    axes[0].plot(t, [float(r["force_x"]) for r in d], label="force_x (drag)")
    axes[0].plot(t, [float(r["force_y"]) for r in d], label="force_y")
    axes[0].set_xlabel("time")
    axes[0].set_title("pressure force on the obstacle", fontsize=10)
    axes[0].legend(fontsize=8)
    axes[1].plot(t, [float(r["total_mass"]) for r in d])
    axes[1].set_xlabel("time")
    axes[1].set_title("total mass in the channel", fontsize=10)
    fig.tight_layout()
    fig.savefig(EXAMPLES / "obstacle" / "obstacle_diagnostics.png", dpi=DPI)


def naca0012():
    subprocess.run([sys.executable, str(TOOLS / "plot_airfoil.py"), str(EXAMPLES / "naca0012" / "naca0012.json"),
                    "--out", str(EXAMPLES / "naca0012" / "naca0012.png"), "--dpi", str(DPI)], check=True)


ALL = {"uniform": uniform, "sod_shock_tube": sod_shock_tube, "obstacle": obstacle, "naca0012": naca0012,
       "oblique_shock": oblique_shock, "cylinder_bow_shock": cylinder_bow_shock}

if __name__ == "__main__":
    names = sys.argv[1:] or list(ALL)
    for n in names:
        if n not in ALL:
            sys.exit(f"unknown example {n!r} (expected: {', '.join(ALL)})")
        ALL[n]()
        print(f"{n}: figures written to examples/compressible/{n}/")
