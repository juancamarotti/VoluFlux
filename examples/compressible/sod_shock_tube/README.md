# Sod shock tube (comparison with the exact solution)

The classic test for compressible solvers: a tube is split by a membrane, with high
pressure gas on the left and low pressure gas on the right. At t = 0 the membrane
bursts. Three waves form:

- a **rarefaction** (expansion fan) running left into the high-pressure gas,
- a **contact discontinuity**, where density jumps but pressure and velocity do not,
- a **shock** running right into the low-pressure gas.

This problem has an exact solution, so the numerical result can be checked point by
point.

## Setup

| | |
|---|---|
| Domain | 1 × 0.01, 200 × 2 squares (dx = dy = 0.005), no solid |
| Gas | ideal, γ = 1.4 |
| Initial state | x < 0.5: ρ = 1, u = 0, p = 1; x > 0.5: ρ = 0.125, u = 0, p = 0.1 |
| Boundaries | transmissive left and right, slip walls top and bottom |
| Time | t = 0 → 0.2, CFL 0.4 (671 steps) |

The split lies on a grid face, so each cell starts fully in one state. The two rows
of cells make it a 2D run of a 1D problem; the vertical velocity stays below 1e-12.

## Run

```sh
./build/cfd_playground run examples/compressible/sod_shock_tube/sod_shock_tube.json
python3 tools/plot_examples.py sod_shock_tube
```

## Result

![Sod tube against the exact solution](sod_shock_tube.png)

Density, velocity and pressure at t = 0.2 (dots: VoluFlux, line: exact). The exact
middle state is p* = 0.303, u* = 0.927, ρ = 0.426 left of the contact and 0.266
right of it. At t = 0.2 the waves are at:

| Wave | Speed | Position |
|---|---|---|
| Rarefaction head | −1.183 | 0.263 |
| Rarefaction tail | −0.070 | 0.486 |
| Contact | 0.927 | 0.685 |
| Shock | 1.752 | 0.850 |

Every wave is in the right place and the plateau values match. The jumps are smeared
over several cells: the scheme is first order (piecewise-constant states, Rusanov
flux, forward Euler) and therefore diffusive. The contact is smeared most, because
no wave steepens it, unlike the shock.

![density at every snapshot](sod_shock_tube_history.png)

Density at every snapshot: the initial jump at x = 0.5 splits into the three waves.

## Convergence

`tests/test_verification.cpp` runs this problem at four resolutions and measures the
L1 density error against the exact solution:

| Cells | L1 density error | Observed order |
|---|---|---|
| 100 | 2.62e-2 | — |
| 200 | 1.79e-2 | 0.55 |
| 400 | 1.17e-2 | 0.61 |
| 800 | 7.53e-3 | 0.64 |

The error falls steadily. With a shock in the solution, a first-order scheme is
expected to converge at a rate between about 0.5 and 1.
