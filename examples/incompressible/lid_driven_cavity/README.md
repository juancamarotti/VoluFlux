# Lid-driven cavity (incompressible, Re = 100)

A square box of fluid is closed by four walls. The top wall (the lid) slides to the
right at constant speed and drags the fluid next to it; the other three walls are at
rest. Viscosity spreads the motion into the box and the fluid settles into one large
vortex, with two small counter-rotating eddies in the bottom corners. The flow is
steady and has no exact solution, but it is one of the most widely used checks of
incompressible solvers, with accurate reference data by **Ghia, Ghia & Shin (1982)**
for the velocity along the two centre lines.

With lid speed U = 1, box size L = 1 and kinematic viscosity ν = 0.01, the Reynolds
number is Re = UL/ν = 100.

## Setup

| | |
|---|---|
| Solver | `incompressible_navier_stokes`: projection method (see [docs/incompressible.md](../../../docs/incompressible.md)) |
| Domain | 1 × 1, 64 × 64 squares (h = 1/64) |
| Fluid | ρ = 1, ν = 0.01 |
| Initial state | at rest |
| Boundaries | left, right, bottom: `no_slip_wall`; top: `moving_wall` with velocity (1, 0) |
| Time | t = 0 → 20, CFL 0.5 (10619 steps, about 18 s in Release). The kinetic energy stops changing after t ≈ 15 |

Each step moves the velocity forward explicitly (upwind convection, viscous fluxes),
then solves a pressure equation that removes the divergence, so the velocity on the
cell faces conserves mass exactly in every cell (largest divergence in the run
1.6e-8). The pressure solve needs 71 conjugate-gradient iterations per step on
average, and only a few once the flow is steady.

## Run

```sh
./build-rel/cfd_playground run examples/incompressible/lid_driven_cavity/lid_driven_cavity.json
python3 tools/plot_cavity.py
```

Open `examples/incompressible/lid_driven_cavity/out/run.pvd` in ParaView for the
fields `velocity`, `pressure` and `divergence`.

## Result

![speed and streamlines](cavity_flow.png)

Speed and streamlines of the steady flow. The main vortex sits above the centre and
slightly towards the lid's direction of motion: the minimum of the stream function,
−0.0995, lies at (0.617, 0.75) to within one cell; Ghia et al. give −0.1034 at
(0.6172, 0.7344). The two weak eddies in the bottom corners are visible in the
streamlines. The fluid is fastest just under the lid and almost at rest in the lower
corners.

![centre-line velocities against Ghia et al.](cavity_centerlines.png)

Horizontal velocity along the vertical centre line (left) and vertical velocity
along the horizontal centre line (right), against the reference data. The largest
difference over all reference points is **0.011** (1.1 % of the lid speed):

| Quantity | VoluFlux 64 × 64 | Ghia et al. |
|---|---|---|
| min u on x = 0.5 | −0.2002 | −0.2109 |
| max v on y = 0.5 | 0.1719 | 0.1753 |
| min v on y = 0.5 | −0.2393 | −0.2453 |

The remaining difference comes mostly from first-order upwind convection, which adds
numerical viscosity and slightly weakens the vortex. It shrinks with the grid: the
largest deviation is 0.103, 0.023, 0.011 and 0.0072 on 16², 32², 64² and 128² cells
(see [docs/incompressible.md](../../../docs/incompressible.md)). The 16 and 32 grids
run as part of the test suite.

The second-order scheme (`"convection": "linear", "integrator": "ssp_rk2"` in
`solver`) removes most of it: on 32 × 32 cells it reaches a largest deviation of
0.0074, better than this 64 × 64 first-order run, at about twice the cost per step.
