# NACA 0012 airfoil in subsonic flow (cell merging)

Subsonic flow past a symmetric NACA 0012 airfoil at 4° angle of attack. The curved
surface cuts the grid in arbitrary places and creates some very small cut cells,
so this example relies on **cell merging**: without it, a cell with 0.5 % fluid sets a
time step 18 times smaller.

## Setup

| | |
|---|---|
| Domain | 3 × 1.5, 240 × 120 squares (dx = dy = 0.0125) |
| Solid | NACA 0012, chord 1, leading edge at (0.8037, 0.7513), truncated at 90 % chord |
| Mesh | 28278 cells, 150 cut, 432 squares fully solid, 90 small cells merged |
| Cell merging | `merge_threshold` 0.5: smallest fluid fraction 0.0051 → 0.503 |
| Gas | ideal, γ = 1.4 |
| Free stream | Mach 0.4 at α = 4° (the inflow is tilted, the airfoil is not), ρ = 1, p = 1 |
| Boundaries | transmissive on all four sides |
| Time | t = 0 → 8, CFL 0.4 (13004 steps, about 52 s in Release). The flow travels 3.8 chords |

**Why the trailing edge is blunt:** near a sharp trailing edge the airfoil becomes
thinner than a cell and splits squares into separate fluid pieces above and below,
which the cut-cell builder rejects. The profile is cut at 90 % chord, where it is
0.029 thick (about 2.3 cells), and closed with a straight base.

The airfoil polygon (121 vertices) was written into the config by:

```sh
python3 tools/naca_airfoil.py --digits 0012 --cut 0.9 --leading-edge 0.8037 0.7513 \
    --into examples/compressible/naca0012/naca0012.json
```

Any NACA 4-digit profile works (e.g. `--digits 2412`). Keep the base at least about
2 cells thick and the vertices off grid lines (hence the odd leading-edge position).

## Run

```sh
./build-rel/cfd_playground run examples/compressible/naca0012/naca0012.json    # use a Release build
python3 tools/plot_examples.py naca0012
```

## Result

![NACA 0012 at Mach 0.4, 4 degrees](naca0012.png)

- **Pressure coefficient** (top left, Cp = (p − p∞) / (½ρU²)): high pressure at the
  leading edge where the flow stagnates (red), and suction over the front of the upper
  surface (blue). The pressure difference between the two sides is the lift.
- **Local Mach number** (top right): the flow speeds up over the upper surface (up to
  Mach 0.42) and slows down at the leading edge and in the wake of the blunt base.
- **Mesh close-ups** (middle), coloured by cell area / square area: merged cells are
  the light cells with a fraction above 1 (up to about 1.5), each made of a small cut
  cell joined to its neighbour. No cell is smaller than half a square.
- **Surface Cp** (bottom left, cut-cell values against x / c): stagnation (Cp ≈ 0.85)
  at the leading edge, a suction peak of Cp ≈ −0.85 at about 5 % chord on the upper
  surface, and the lower surface near Cp ≈ 0. The gap between the curves is the lift.
- **Force coefficients** (bottom right): after the impulsive start, Cl dips to 0.23
  and then rises slowly. At t = 8, Cl = 0.31 and Cd = 0.12.

## How to read this

The pattern is right, but the coefficients are not accurate yet:

- **Cl is low and not converged.** It is still rising at t = 8 and below the
  inviscid estimate 2πα / √(1 − M²) ≈ 0.48.
- **Cd should be 0** for inviscid subsonic flow (no viscosity, no shocks). The
  first-order scheme is diffusive and the blunt base adds drag.
- **The outer boundaries are too close and not proper far-field conditions.** They
  sit 0.75 chord above and below the airfoil, and transmissive boundaries do not hold
  the free-stream state, so the pressure level far from the airfoil drifts.

Accurate coefficients need a characteristic far-field boundary condition, a larger
domain and a second-order scheme.
