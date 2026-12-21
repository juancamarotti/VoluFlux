# Design and implementation

[Back to the README](../README.md)

## Code layout

```
core/include/cfd/core/   one header per class:
  types.hpp       IDs, Vec2, Polygon, vector helpers
  measures.hpp    polygon area/centroid, segment measures
  node.hpp, cell.hpp, face.hpp, condition.hpp   entities (+ CellKind, FaceKind)
  model_part.hpp, model.hpp, cell_field.hpp, face_field.hpp
  cell_faces.hpp  faces of every cell, for the gather loops
  parallel.hpp    parallel_for, parallel_sum (the only OpenMP code)
geometry/include/cfd/geometry/   cfd::geometry — polygon validation, subtraction (Boost.Geometry)
finite_volume/include/cfd/fv/    cfd::fv — CartesianGrid, GridCellMap, CutCellBuilder,
                                 boundary tags, closure check
io/include/cfd/io/               cfd::io — RunConfig, JSON loader, VTK (.vtu/.pvd) and
                                 diagnostics.csv writers
cli/                             cfd_playground executable (run driver)
examples/{compressible,incompressible}/<name>/   config, README and figures of each example
tools/                           check_vtu.py (sanity checks), plot_vtu.py (PNG of a field),
                                 naca_airfoil.py (profile generator), plot_airfoil.py,
                                 plot_examples.py (figures of the example READMEs),
                                 plot_cavity.py (lid-driven cavity figures)
fluid_dynamics/                  both flow solvers, one library (cfd::fluid_dynamics):
  compressible/include/cfd/fluid/compressible/      cfd::fluid::compressible — compressible
                                 Euler: Conserved/Primitive states, ideal-gas conversions and
                                 admissibility, fluxes, boundary settings, FluidSolution,
                                 CompressibleEulerSolver, ExactRiemannSolver, ObliqueShock
  incompressible/include/cfd/fluid/incompressible/  cfd::fluid::incompressible — incompressible
                                 Navier-Stokes (projection method, see
                                 [incompressible.md](incompressible.md)): IncompressibleSolution,
                                 WallVelocities, IncompressibleBoundaries, ProjectionGeometry, SparseMatrix,
                                 AlgebraicMultigrid, IncompleteCholesky, conjugate_gradient,
                                 PressureProjection, IncompressibleSolver
  compressible/src/, incompressible/src/   sources
tests/    CTest executables with a small header-only check harness
```

The libraries depend on each other in this order: `core` → `geometry` →
`finite_volume`; `core` → `fluid_dynamics`; `io` uses both; the `cli` executable ties
them together.

## Model and model parts

- Entities are created only on a root part and only before `FreezeTopology()`.
  Freezing checks that every outer/embedded face has exactly one condition.
- `Add*` on submodel parts requires frozen topology, is idempotent, propagates to
  ancestors and applies closure: cell → faces + nodes, face → nodes,
  condition → face + nodes (never adjacent cells).
- Getters on a subpart check membership. Errors: `std::invalid_argument` (bad input),
  `std::out_of_range` (unknown/non-member ID), `std::logic_error` (wrong state).

## Cut-cell mesh

- No solid, or one simple polygon (either orientation). The polygon may extend beyond
  the domain: it is clipped, so a ramp or a step can sit on an outer side, and the
  covered parts of the outer sides get no faces. No vertex may lie on the domain
  boundary, and the solid may not cover the whole domain.
- Per background square the fluid region `C_i \ Ω_s` must be one piece without holes
  or self-touching points, and each shared grid edge may carry at most one open
  interval. Walls lying on grid edges are supported and counted once (owned by the
  fluid side). Everything else is rejected with the square index and the reason.
- Grid lines may have any spacing. `StretchedAxis` places them so that the spacing at
  distance d from the nearest fine interval is `min(max_size, a + ln(growth)·d)`, with
  `a = size·ln(growth)/(growth − 1)`: the lines divide the integral of 1/h into equal
  parts. Neighbouring squares differ by at most the factor `growth`, squares in a fine
  interval are at most `size`, and both ends are met exactly. Fluid fractions refer to
  the background square of the cell.
- The gradients and two-point differences use real centroid distances. On stretched
  grids they are second order as long as the spacing changes smoothly (measured: see
  [verification](verification.md) and [incompressible](incompressible.md)); a sudden
  jump in spacing would make them locally first order.
- Tolerance: `max(1e-10 · h_min, 1000 · ε · L)` (L = largest absolute domain
  coordinate). Vertices within the tolerance are merged, and snapped onto grid lines.
  Fluid pieces thinner than the tolerance are treated as round-off and dropped; a
  cell whose area changes by more than `1e-8 ·` square area after merging is rejected.
- Every cell is checked for closure (`|Σ A n| ≤ 1e-12 (width + height)`) before any entity is
  created; on error the model part is left unchanged.
- IDs: cell `1 + i + nx·j`; nodes, faces and conditions numbered sequentially.
- Cell merging (`mesh.merge_threshold`, e.g. 0.5): after the per-square cells pass
  the checks, each cut cell with fluid fraction below the threshold joins one face
  neighbour at or above it, preferring the face that points away from the wall, then
  the longest. The two polygons are joined along their shared face, which is removed;
  the merged cell keeps the neighbour's ID and grid index, and the map returns that ID
  for every square it covers. A small cell with no eligible neighbour, or whose union
  would touch itself, stays unmerged. The solver is unchanged: a merged cell is just a
  larger polygonal control volume, so conservation and closure still hold exactly.
  `fluid_fraction` in the `.vtu` files is cell area / square area and exceeds 1 for
  merged cells.
- Known limitation: a solid vertex exactly on a grid line (not at a grid node) with the
  solid on one side forms a pinch point and is rejected; move the vertex or the grid.

## Solver

- Residual `R_i = Σ A_f F_f` with each internal face evaluated once (owner `+=`,
  neighbour `-=`); transmissive faces use the physical flux of the interior state,
  slip walls (outer `slip_wall` and every `solid_wall` face) the wall flux `(0, p* n, 0)`,
  far-field faces the numerical flux between the interior and the fixed far-field
  state, and characteristic faces the physical flux of the characteristic boundary
  state (the far-field wave speed enters the time step for both).
- `characteristic` boundary state: the outgoing wave keeps its interior relation
  `p − p_i + Z_i (uₙ − uₙi) = 0`, the incoming one takes the far field,
  `p − p_e − Z_e (uₙ − uₙe) = 0`, with impedances `Z = ρc`; entropy and tangential
  velocity come from the upwind side; supersonic inflow/outflow take the far-field /
  interior state. The textbook Riemann invariants uₙ ± 2c/(γ−1) were tried first
  and rejected: they assume equal entropy inside and outside, and turned a
  low-density gas leaving the domain into a spurious expansion (pressure error 0.47).
  The fixed `farfield` condition imposes all variables through a dissipative flux,
  which also pulls outflowing gas towards the free stream.
- Numerical flux on internal and far-field faces (`solver.flux`):
  - `rusanov`: one dissipation speed for all waves; robust, very diffusive.
  - `hllc` (Toro, Einfeldt wave speeds from Roe averages): restores the contact and
    shear waves, so contacts and slip lines stay sharp. Slip walls use the wall
    flux for both choices.
  - HLLC is known to develop the carbuncle instability on strong shocks aligned with
    the grid. In the Mach 3 cylinder case it shows only a stable quarter-cell kink of
    the bow shock next to the symmetry plane; no fix (e.g. HLL blending near strong
    shocks) is implemented yet.
- Slip-wall pressure `p*` (`solver.wall_pressure`), with uₙ the velocity towards the wall:
  - `reflected` (default): `p + ρuₙ² + (|uₙ| + c)ρuₙ`, the Rusanov flux against the
    mirrored state. Negative once gas leaves the wall faster than about `c/γ`.
  - `exact`: the exact wall Riemann problem; a reflected shock for uₙ > 0, a
    rarefaction `p (1 + (γ−1)uₙ/(2c))^(2γ/(γ−1))` for uₙ ≤ 0. Positive until vacuum
    (uₙ ≤ −5c for γ = 1.4). Checked against `ExactRiemannSolver` to 1e-9.
- Reconstruction (`solver.reconstruction`):
  - `constant` (default): cell averages, first order.
  - `linear`: least-squares gradients of ρ, u, v, p (weights 1/|d|², over cells sharing
    an internal face; works unchanged on cut and merged cells), limited with
    Barth–Jespersen so face values stay within the range of the cell and its
    neighbours. A cell whose neighbours do not span two directions keeps a zero
    gradient; a face value with ρ ≤ 0 or p ≤ 0 falls back to the cell average. All
    faces, including walls, far-field and transmissive faces, use the face values.
- Time integration (`solver.integrator`): `forward_euler`, or `ssp_rk2` (Heun, same
  CFL limit, two residual evaluations per step). `linear` with `forward_euler` is
  rejected by the config loader because it is unstable.
- `EstimateDt` returns `CFL · min_i V_i / Σ_e A_e λ_e` over all faces of each cell and
  reports the limiting cell; the caller clips to the end time.
- `Advance` evaluates the residual once, then tries `dt, dt/2, …` (at most 12
  halvings) until every trial state is finite with `ρ > 0`, `p > 0` (with `ssp_rk2`:
  both stages; a nonphysical wall pressure in the second stage also triggers a
  retry). Only an accepted update is committed. A nonphysical slip-wall pressure of
  the current state stops the step with an error.
- The solid force in `diagnostics.csv` uses cell averages; with `linear` it differs
  from the force the solver applies by the reconstruction error.
- Rest-state test tolerance: every conserved component stays within `1e-12` of the
  initial value over 50 steps (oblique, grid-aligned and circular solids).

## Parallel loops

Both solvers run on several threads with OpenMP (`core/parallel.hpp`; optional, CMake
option `CFD_ENABLE_OPENMP`). Results are identical bit for bit for every number of
threads, and without OpenMP:

- a face loop only writes the flux of its own face; every cell then gathers the fluxes
  of its faces (`CellFaces`) in increasing face order. No two threads write to the same
  cell, and the sums are rounded as in a serial loop over the faces;
- `parallel_sum` adds blocks of 1024 terms and then the block sums in order;
- if several indices throw, the exception of the lowest one is rethrown.

Mesh generation, file output and the set-up of the multigrid levels are serial, and so is
the `incomplete_cholesky` preconditioner. The gain is limited by the memory speed and, on
small grids, by the cost of starting the threads.

## Known limitations

- Physics: inviscid. First order by default; the second-order option is limited
  (Barth–Jespersen), so it drops to first order at shocks and smooth extrema, and costs
  about 3× more per step. Outer sides are `transmissive` (holds no free stream; may
  reflect oblique waves), `slip_wall`, `farfield` (a fixed exterior state through the
  numerical flux; exact for supersonic inflow) or `characteristic` (linearized
  characteristics: exactly non-reflecting only for waves normal to the boundary, and
  no far-field vortex correction for lifting bodies).
- The default (`reflected`) slip-wall pressure becomes negative for flow leaving a
  wall faster than about `c/γ` and the run stops (impulsive starts above roughly Mach
  0.7 past blunt bodies, and second-order runs with strong expansions behind bodies).
  Use `wall_pressure: exact` there.
- Geometry: one simple polygon (it may extend beyond the domain). A square whose fluid part is
  split into pieces is rejected, so solids thinner than about two cells (sharp trailing
  edges) need a blunt end. A vertex exactly on a grid line can create a pinch point and
  is rejected; shift the polygon slightly.
- Without `mesh.merge_threshold`, small cut cells limit the global time step; the CLI
  warns when the limiting cell has a fluid fraction below 0.1.
- Stretched grids refine along whole rows and columns, not around a curved solid only.
- ASCII VTK output.

## Deviations from the specification

The code follows the *CFD Playground implementation specification v0.2*, stages 1–6
(§10.1), with these differences:

- CMake targets are named `cfd_core`, … with aliases `cfd::core`, … instead of bare
  `core`, to avoid name clashes when embedded in another project.
- `Add*` requires frozen topology, so cell closure always sees the final face list
  (the spec says to populate subparts after topology is complete).
- Additions beyond the API outline: `ModelPart::FreezeTopology`, `IsTopologyFrozen`,
  `FullName`, `IsRoot`, `Has*`, `HasSubModelPart`; `Model::HasModelPart`;
  `Cell::GridIndex`; `CellField::IndexOf/IdAt/Size/Values` and an initial value.
- `CellField<T>` lives in `core` (it depends only on `ModelPart`).
- `CutCellBuilder::Build` is `const`; the builder stores a copy of the grid.
  Additions: `CutCellBuilder::Tolerance`, `CartesianGrid::XLine/YLine/SquareArea/FluidFraction`,
  stretched grids (`StretchedAxis`; the specification has uniform grids only),
  `GridCellMap::Nx/Ny`, and `fv::closure_vector`.
- Physics additions: `max_wave_speed`, `reflect`, `wall_pressure`, `is_admissible`,
  `admissibility_error`, `validate_gamma`, and the `InadmissibleState` exception (so the
  time integrator can retry only on inadmissible states). Flux functions reject
  non-unit normals.
- Solver additions: `CompressibleEulerSolver::ComputeResidual` (public for
  verification), `Gamma`, an optional limiting-cell output of `EstimateDt`;
  `FluidSolution::Field/Part`; `BoundarySettings::Has` and a constructor presetting
  `solid_wall` to slip. `fluid_dynamics` links only `core` for now (it does not need
  the FV builder).
- The worked one-step regression is run on a full 3×3 mesh: only the centre cell and
  its open neighbours carry the prescribed states, other cells are at rest so that
  distant walls stay admissible.
- Command line: optional `--output-dir <dir>` overrides the configured output directory
  (used by the tests so example runs do not write into the source tree).
- The obstacle example uses inflow velocity 0.5 instead of 1.0: with an impulsive start
  at 1.0 the rear face of the obstacle sees `u·n = -1` and the approximate wall pressure
  `p*` becomes negative (spec §6.1), which the solver correctly reports as an error.
- `solver.flux: hllc`, an HLLC flux next to the spec's Rusanov flux (the default).
- `solver.integrator: ssp_rk2`, `solver.reconstruction` and `solver.wall_pressure`
  (second order in space and time, exact wall pressure); the spec's scheme stays the
  default. `CompressibleEulerSolver` takes these choices as one `SolverOptions`.
- A fourth boundary type, `characteristic` (far field by linearized
  characteristics), sharing `boundaries.farfield` with `farfield`.
- A third boundary type, `farfield` (fixed exterior state, numerical flux), configured
  with `boundaries.farfield`; used for supersonic inflow in the bow-shock example.
- The solid polygon may extend beyond the domain (the spec requires it strictly
  inside); this allows ramps and steps on an outer side.
- Extensions beyond v0.2: cell merging (`mesh.merge_threshold`, off by default), the
  solid force columns in `diagnostics.csv`, the NACA 0012 example and
  `tools/naca_airfoil.py`, `tools/plot_airfoil.py`, `tools/plot_examples.py`, and a
  folder per example with its own README and figures.
- Points in `.vtu` files are shared between cells (one per node) instead of duplicated.
- Verification additions: `cfd::fluid::compressible::ExactRiemannSolver` (Toro's exact solver),
  `cfd::fluid::compressible::ObliqueShock` (θ-β-M relation) and
  the Python tools in `tools/`.
- Interval end points on grid edges are inserted into the cell polygons as collinear
  vertices, so every face's nodes are vertices of the polygons of its cells.
