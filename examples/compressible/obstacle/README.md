# Flow past a rectangular obstacle (cut cells)

Gas flowing through a channel hits a rectangle. This exercises the cut-cell mesh
(the rectangle's sides do not line up with the grid), the slip-wall flux on the
solid, and the force on the solid.

## Setup

| | |
|---|---|
| Domain | 1 × 0.5, 40 × 20 squares (dx = dy = 0.025) |
| Solid | rectangle [0.41, 0.56] × [0.16, 0.34] (blocks 36 % of the channel height) |
| Mesh | 770 cells: 744 regular, 26 cut, 30 squares fully solid. Smallest fluid fraction 0.4 |
| Gas | ideal, γ = 1.4 |
| Initial state | ρ = 1, u = (0.5, 0), p = 1 everywhere (Mach 0.42), started impulsively |
| Boundaries | transmissive left and right, slip walls top and bottom (channel walls) |
| Time | t = 0 → 0.5, CFL 0.4 (479 steps) |

The spec suggests u = 1.0. With that, the gas suddenly leaving the rear face of the
rectangle makes the slip-wall pressure negative, and the solver stops with an error
instead of clipping it, so this example uses u = 0.5 (see the main README).

## Run

```sh
./build/cfd_playground run examples/compressible/obstacle/obstacle.json
python3 tools/plot_examples.py obstacle
```

## Result

![pressure and speed around the obstacle](obstacle.png)

- **t = 0.025:** right after the start, gas piles up against the front face
  (p ≈ 1.4, red) and expands behind the rear face (p ≈ 0.75, blue). These are pressure
  waves being launched.
- **t = 0.26:** the waves travel at the speed of sound relative to the flow. The
  compression runs upstream at c − u ≈ 0.68 and has reached x ≈ 0.2. The expansion
  runs downstream at c + u ≈ 1.68 and has already left through the right boundary.
- **t = 0.5:** the compression has almost reached the inlet. The front face stays at
  stagnation pressure, and a low-pressure region remains behind the obstacle.
- **Speed at t = 0.5 (cell edges drawn):** the gas nearly stops in front of and behind
  the obstacle and speeds up to about 0.7 through the two gaps, because the same mass
  flow has to pass through 64 % of the channel height. The cut cells along the top
  and bottom of the rectangle are visible as the partial cells on the wall.

![force and mass history](obstacle_diagnostics.png)

- **Force on the obstacle** (left): the drag starts high (0.30) from the impulsive
  start, then settles to about 0.13 as the pressure field develops. The vertical
  force stays at round-off (about 1e-17): the setup is symmetric.
- **Total mass** (right): constant until the compression wave reaches the inlet
  (t ≈ 0.2), then rises by 2 %. A transmissive boundary copies the interior state, so
  the denser gas keeps flowing in. A real inflow condition that holds the free-stream
  state would prevent this; it is a known limitation.

## How to read this

This is a start-up transient, not a steady state. The model is inviscid, so there is
no boundary layer, separation or vortex shedding: the wake is a pressure and
blockage effect only. The grid is coarse (6 cells across the obstacle) to keep the
example fast.
