# Uniform flow (free-stream preservation)

The simplest possible check: a gas moving uniformly through an empty box must stay
exactly uniform. Every face then sees the same state on both sides, the Rusanov flux
reduces to the physical flux, and the fluxes of each cell cancel. Any deviation
would point to an error in the face geometry, the flux or the time stepping.

## Setup

| | |
|---|---|
| Domain | 1 × 0.5, 40 × 20 squares (dx = dy = 0.025), no solid |
| Gas | ideal, γ = 1.4 |
| Initial state | ρ = 1, u = (1, 0), p = 1 (Mach 0.85) |
| Boundaries | transmissive on all four sides |
| Time | t = 0 → 0.1, CFL 0.4 (68 steps) |

## Run

```sh
./build/cfd_playground run examples/compressible/uniform/uniform.json
python3 tools/plot_examples.py uniform      # figure below
```

Output: `examples/compressible/uniform/out/` (`run.pvd` for ParaView, `diagnostics.csv`).

## Result

![uniform flow](uniform.png)

- Left: speed |u| at the final time, with the cell edges drawn. Every cell has
  |u| = 1.
- Right: total mass, minimum pressure and minimum density relative to the initial
  state over time. All three deviations are exactly 0 (not merely small), because
  identical states give bit-identical fluxes that cancel exactly.

The same property is tested with a solid in place (gas at rest around a slanted
solid, a grid-aligned solid and a polygonal cylinder, with and without cell merging)
in `tests/test_euler_solver.cpp`.
