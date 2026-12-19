# Incompressible solver

[Back to the README](../README.md)

Status: complete (stages 1–3). Run it from the command line with
`"solver": {"type": "incompressible_navier_stokes", ...}` (keys in
[usage.md](usage.md), "Incompressible runs"); example:
[lid-driven cavity](../examples/incompressible/lid_driven_cavity/README.md).

## Equations

Constant density ρ and kinematic viscosity ν:

    ∂u/∂t + ∇·(u ⊗ u) = −(1/ρ) ∇p + ν ∇²u,    ∇·u = 0

## Discrete operators

Cell-centred finite volumes on the cut-cell mesh. Velocity and pressure live at
cell centroids; every face also carries a normal velocity q_f (along the face
normal, out of the owner), which is the discretely divergence-free transport
velocity.

| Operator | Definition |
|---|---|
| divergence | `D_i = Σ_f A_f q_f^out` (q^out = ±q_f out of cell i) |
| face gradient | `g_f = (p_N − p_O)/d_f`, `d_f = (x_N − x_O)·n_f` (projected centroid distance); `(p_out − p_O)/d_f` on outflow faces; 0 on walls and inflows |
| pressure matrix | `(M p)_i = Σ_f (A_f/d_f)(p_i − p_nb)` over internal faces: symmetric, positive semidefinite |
| cell gradient | `G_i = (1/V_i) Σ_f A_f (x_f − x_i) g_f^out` |

`M = −div·grad` exactly, so the projection `q_f ← q_f − s g_f` with `M p = −D/s`
(`s = dt/ρ`) leaves every cell with zero net flux, to the solver tolerance. The
cell gradient is the cell reconstruction of the same face gradients, so the cell
velocity correction `−s G_i` is consistent with the face correction.

## Pressure solve and gauge

`M p = b` is solved by conjugate gradients with a Jacobi preconditioner
(`SparseMatrix`, `conjugate_gradient`). `M` has one constant null vector per
connected fluid region (cells linked by internal faces, found by
`ProjectionGeometry`). An outflow face fixes the pressure there: it adds `A_f/d_f` to
the owner's diagonal and `A_f p_out/d_f` to the right-hand side, so a region with an
outflow has a positive definite system and no gauge. In a region without one, the
mean of `b` is removed before the solve (solvability) and the area-weighted mean
pressure is set to 0 afterwards (gauge); its boundary flux (inflows) must cancel,
otherwise no divergence-free projection exists and the run is rejected. Convergence is measured relative to the
cell flux magnitudes, so an already divergence-free field needs no iterations. A
solve that does not converge throws `SolverFailure` and leaves the fields unchanged.

## Time step (IncompressibleSolver)

Explicit projection (Chorin) method. Every boundary tag has a condition
(`IncompressibleBoundaries`):

| Kind | Velocity | Pressure | Face flux q_f |
|---|---|---|---|
| wall | no slip: wall velocity, tangential (a moving lid) or 0 | zero normal gradient | 0 |
| inflow | prescribed u_in (viscous flux to it, convects u_in in) | zero normal gradient | u_in·n |
| outflow | zero normal gradient (no viscous flux, convects u_O out) | prescribed p_out | from the projection |

The embedded solid is always a stationary wall. One step of size dt,
`s = dt/ρ`:

1. **Predictor**, explicit Euler: `u*_i = u_i + dt/V_i [−Σ_f A_f q_f u_up + ν Σ_f A_f (u_nb − u_i)/d_f]`.
   Convection is upwind, transported by the face velocities q_f (zero on walls);
   viscous fluxes are two-point, with the wall velocity and the centroid-to-wall
   distance on wall faces. The old pressure is not used (non-incremental method).
2. **Face velocities** `q*_f = (w_O u*_O + w_N u*_N)·n_f`, linear in the projected
   distances; walls keep `u_w·n = 0`.
3. **Pressure** `M p = −(ρ/dt) D(q*)` by conjugate gradients, with the region gauge.
4. **Face correction** `q_f = q*_f − s (p_N − p_O)/d_f`.
5. **Cell correction** `u_i = u*_i − s G_i(p)` (consistent cell gradient).
6. **Mass check**: every cell's net flux must be below `mass_tolerance` (1e-8) times
   the largest cell flux magnitude, and all values finite; otherwise `SolverFailure`.

Every step works on copies, so a failure leaves the solution unchanged.
`Initialize` interpolates the initial cell velocities to the faces and projects
them, so a run starts divergence-free.

**Time-step estimate**: per cell, `dt·(Σ_f A_f max(q_f^out, 0) + ν Σ_f A_f/d_f)/V_i ≤ CFL`.
For CFL ≤ 1 the explicit update is a convex combination (no new extrema). It covers
advection and viscosity and is dominated by small cut cells: around a cylinder on a
24 × 24 grid the viscous step is 9.4e-7 without merging and 5.9e-3 with
`merge_threshold` 0.5 (regular grid: 1.4e-2). Use cell merging.

**Checked input**: density > 0, viscosity ≥ 0, a condition for every boundary
tag, finite velocities and pressures, wall velocities tangential on every face (walls are impermeable), embedded walls
stationary.

## Second order (`convection: linear`, `integrator: ssp_rk2`)

- **Convection:** the face value is the upwind cell value plus its velocity gradient
  times the centroid-to-face vector. Gradients are weighted least squares (weights
  1/|Δx|²) over the face neighbours and the wall and inflow values at boundary face
  centroids, limited per component with Barth–Jespersen so no face value leaves the
  range of the neighbours. Degenerate stencils fall back to first order.
- **Time:** two-stage SSP-RK2 (Heun). Stage 1 is the forward-Euler step above with
  its projection (s = dt/ρ); stage 2 forms ½uⁿ + ½(u¹ + dt L(u¹)) and projects it with
  s = dt/(2ρ), so the pressure is the physical pressure of the step. Two pressure
  solves per step. Boundary velocities are evaluated at the stage times.
- **Time step:** the convective part of the bound counts twice (each Euler stage of a
  limited linear scheme is bounded for half the upwind step); the viscous part is
  unchanged. Linear convection with forward Euler is rejected (unstable).
- **No incremental pressure projection:** with explicit viscous terms, carrying the
  old pressure into the predictor and solving for the increment gives exactly the same
  face and cell velocities (the old pressure gradient cancels in the update). It only
  matters with implicit viscosity.
- **Boundary velocities may vary in space and time:**
  `IncompressibleBoundaries::SetWall(tag, profile)` with `profile(x, t)` evaluated at
  face centroids (tangential, checked at t = 0). Used for the Taylor–Green test;
  not yet available in the configuration file.

## Geometry checks and limitations

- The two-point gradient is the derivative along the centroid line; it equals the
  normal derivative only when that line is parallel to the face normal. Regular
  cells are orthogonal. Cut and merged cells are not: the normal gradient then has
  an error proportional to the tangential pressure variation, which is not
  corrected (no non-orthogonal correction yet), so accuracy next to embedded walls is
  reduced (about first order).
- `ProjectionGeometry` rejects, with the face and cell IDs, any internal face whose
  projected distance is not positive or whose centroid-line cosine is below a limit
  (default 0.1). Measured cosines: about 0.72–0.77 at worst around a cylinder, with or
  without merging.
- **Non-convex cut cells.** A sharp solid corner between grid lines, or a coarse
  polygon whose merged cells become L-shaped, can put the cell centroid behind one of
  its wall faces, so the projected centroid-to-wall distance is negative or tiny.
  Where it is below `min_cosine` times the centroid-to-face distance, the distance
  from the centroid to the wall segment is used instead (always positive). The run
  logs how many faces use it (`ProjectionGeometry::SegmentDistanceFaces()`); a
  square obstacle has a few. It only enters the viscous wall flux and the time step.
- Walls contribute no pressure gradient to the cell reconstruction, so the cell
  gradient in wall cells keeps only half of the wall-normal component (exact
  elsewhere for linear pressure). The face velocities, which carry the mass, are not
  affected.

## Verification

`tests/test_incompressible_projection.cpp` (operators and projection):

| Check | Result |
|---|---|
| face gradient of sin(2x) cos(3y), n = 16 → 64 | order 2.00 |
| interior cell gradient, same field | order 2.00 |
| Poisson solve with exact solution cos(πx) cos(πy) | order 1.99–2.00 |
| projection of a non-solenoidal field, 32 × 32 | max divergence 66 → 2e-8 (133 iterations) |
| projection around a cylinder, without / with merging | reduction by about 10 orders |
| two regions separated by a wall | zero mean pressure in each, divergence-free |
| failures | non-converging solve, permeable wall, invalid sizes, invalid geometry |

`tests/test_incompressible_solver.cpp` (time stepping):

| Check | Result |
|---|---|
| fluid at rest around a cylinder (merged cut cells) | velocity, pressure and face velocities stay exactly 0; no pressure iterations |
| non-solenoidal initial field around a cylinder | `Initialize` reduces the divergence by > 8 orders; every step stays divergence-free |
| two cavities separated by a wall, both lid-driven | zero mean pressure in each region |
| time step at rest | exactly `CFL h²/(6ν)`, limited by a corner cell; reduced by flow and by unmerged cut cells |
| invalid input | missing wall tag, normal wall velocity, moving embedded wall, density, viscosity, dt, foreign solution |
| failures | non-converging pressure solve and failed mass check leave the solution unchanged |

**Lid-driven cavity, Re = 100** (lid velocity 1, ν = 0.01), steady state against
Ghia, Ghia & Shin (1982): largest deviation over 11 points of u on x = 0.5 and 10
points of v on y = 0.5.

| Grid | t | Max deviation | u_min on x = 0.5 (Ghia −0.2109) | v_max on y = 0.5 (0.1753) | v_min (−0.2453) |
|---|---|---|---|---|---|
| 16 × 16 | 15 | 0.103 | −0.1665 | 0.1484 | −0.1956 |
| 32 × 32 | 15 | 0.023 | −0.1878 | 0.1641 | −0.2231 |
| 64 × 64 | 20 | 0.011 | −0.1998 | 0.1717 | −0.2380 |
| 128 × 128 | 25 | 0.0072 | −0.2066 | 0.1756 | −0.2454 |

The 16 and 32 grids run in CTest; first-order upwind convection adds numerical
viscosity, so coarse grids underpredict the vortex strength.

`tests/test_incompressible_open.cpp` (inflow and outflow):

| Check | Result |
|---|---|
| plane Poiseuille flow, Re = 10, 64 × 16 channel of length 4, uniform inflow, t = 8 | velocity profile within 0.006 of `6U y(H − y)/H²` (u_max 1.5), dp/dx −1.1907 (exact −1.2), \|v\| < 1.3e-6 |
| mass balance | outflow = inflow to round-off |
| outlet pressure raised by 2.5 | pressure shifts by 2.5 everywhere, velocity unchanged |
| square obstacle with corners between grid lines | 4 faces use the segment distance; runs divergence-free |
| invalid | inflow into a closed region, open boundary on the solid, non-finite values |

`tests/test_incompressible_second_order.cpp`:

| Check | First order (upwind, forward Euler) | Second order (linear, SSP-RK2) |
|---|---|---|
| Taylor–Green vortex on [0, π]², ν = 0.05, t = 1, walls moving with the exact solution: relative L2 velocity error on 16² / 32² / 64² | 6.1e-2 / 3.2e-2 / 1.6e-2 (order 0.97) | 2.0e-3 / 5.3e-4 / 1.4e-4 (order 1.94) |
| Lid-driven cavity Re = 100, 32 × 32: largest deviation from Ghia | 0.023 | 0.0074 (u_min −0.2105, Ghia −0.2109) |
| Fluid at rest around a cylinder (merged cut cells) | stays at rest | stays at rest |

**Command line** (CTest): a 24 × 24 cavity with an embedded cylinder, a cavity with a
sharp-cornered obstacle, and a channel with inflow, outflow and a square obstacle run
end to end and write snapshots, `run.pvd` and `diagnostics.csv`. A wall velocity with
a normal component and an inflow into a closed cavity are rejected with their
messages.

## Running and output

Each run logs the mesh, the number of fluid regions and the smallest face cosine,
the initial projection (divergence before and after, pressure iterations), the cell
that limits the first time step, and every `write_every` steps the time, time step,
pressure iterations and largest divergence. `diagnostics.csv` has one row per step:
`step,time,dt,pressure_iterations,pressure_residual,max_divergence,kinetic_energy`.
Snapshots hold `velocity`, `pressure` and `divergence` per cell.
