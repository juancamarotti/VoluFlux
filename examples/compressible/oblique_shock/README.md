# Supersonic flow over a ramp (oblique shock, exact solution)

A uniform Mach 2 flow runs along a flat wall that bends upward by θ = 10°. The wall
turns the flow, and because the flow is supersonic the turn happens through a
straight **oblique shock** attached to the corner. Gas-dynamics theory gives this
shock exactly: its angle β follows from the θ-β-M relation

    tan θ = 2 cot β (M₁² sin² β − 1) / (M₁² (γ + cos 2β) + 2)

and the jump across it from the normal-shock relations applied to M₁ sin β. Behind
the shock the flow is uniform again and parallel to the ramp. This makes the case
a clean check of the solver (shock capturing, conservation) and the cut-cell wall
(the flow must follow a wall that cuts the grid at an angle).

For M₁ = 2, θ = 10°, γ = 1.4 (weak shock):

| | Theory |
|---|---|
| Shock angle β | 39.314° |
| Pressure ratio p₂/p₁ | 1.7066 |
| Density ratio ρ₂/ρ₁ | 1.4584 |
| Mach number behind the shock M₂ | 1.6405 |
| Flow direction behind the shock | 10° (parallel to the ramp) |

`cfd::fluid::compressible::ObliqueShock` computes these values (unit-tested against the NACA 1135
tables); `tools/plot_examples.py` has the same relations in Python.

## Setup

| | |
|---|---|
| Domain | 2 × 1, 200 × 100 squares (dx = dy = 0.01) |
| Solid | ramp starting at x = 0.5 on the bottom wall, rising at 10°. The polygon extends below and to the right of the domain and is clipped to it |
| Mesh | 18020 cells, 150 cut, 86 small cells merged (`merge_threshold` 0.5) |
| Gas | ideal, γ = 1.4 |
| Free stream | ρ = 1.4, p = 1 (so c = 1), u = (2, 0): Mach 2 |
| Boundaries | bottom: slip wall; left, right, top: transmissive |
| Time | t = 0 → 3, CFL 0.4 (8054 steps, 19 s in Release). The flow crosses the domain three times; the solution is steady |

**Boundaries.** In supersonic flow no signal travels upstream, so the left boundary
can be transmissive: the cells next to it never change and keep feeding the free
stream. The flow leaves through the right and top sides, also supersonic, where
transmissive is the natural outflow condition.

## Run

```sh
./build-rel/cfd_playground run examples/compressible/oblique_shock/oblique_shock.json
python3 tools/plot_examples.py oblique_shock
```

## Result

![pressure and Mach number with the theoretical shock](oblique_shock.png)

Pressure (left) and Mach number (right) of the steady solution. The white dashed
line is the theoretical shock at β = 39.31° from the ramp corner. The computed shock
lies on it, starting at the corner. Ahead of it the flow is undisturbed (p = p₁,
Mach 2). Behind it, the flow is uniform and slowed to Mach 1.64. The shock is
smeared over several cells, the more so as it runs diagonally across the grid:
the first-order scheme is diffusive.

![profiles along x = 1.2](oblique_shock_profiles.png)

Pressure, density and Mach number along the vertical line x = 1.2 (dots) against
the exact solution (line): free stream above the shock, the theoretical plateau
below it, down to the ramp (grey). The plateaus match. Close to the ramp the density
dips slightly below the plateau: this is the numerical entropy layer that a
first-order scheme creates at the corner and carries along the wall.

## Comparison and grid convergence

Averages over the region behind the shock, clear of the smeared shock and of the
wall (0.9 < x < 1.6), and the shock angle fitted to the mid-pressure line:

| dx | p₂/p₁ | error | ρ₂/ρ₁ | error | M₂ | error | flow angle | β |
|---|---|---|---|---|---|---|---|---|
| 0.02 | 1.6688 | −2.2 % | 1.4284 | −2.1 % | 1.6458 | +0.3 % | 9.48° | 39.76° |
| 0.01 (this example) | 1.6920 | −0.86 % | 1.4456 | −0.88 % | 1.6407 | +0.01 % | 9.80° | 39.51° |
| 0.005 | 1.7034 | −0.19 % | 1.4545 | −0.27 % | 1.6391 | −0.09 % | 9.96° | 39.39° |
| theory | 1.7066 | | 1.4584 | | 1.6405 | | 10° | 39.31° |

All quantities converge to the exact values as the grid is refined. The remaining
error has one main cause: next to the wall, the first-order scheme turns the flow
slightly less than 10° (9.48° on the coarse grid), so the shock is slightly weaker.
This wall error shrinks with the cell size.

`tests/test_verification.cpp` runs a smaller version of this case (1 × 0.5 domain,
two grids) on every build and checks that the post-shock state is within 5 % of
theory, that the error drops on the finer grid, and that the shock angle is within 1°.
