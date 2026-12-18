# VoluFlux

2D cut-cell finite-volume CFD playground in C++20, following the *CFD Playground
implementation specification v0.2* (compressible Euler on a Cartesian grid with a
stationary embedded polygon).

## Status

| Stage (spec §10.1) | State |
|---|---|
| 1. Foundation: CMake, model/model parts/entities, CTest | done |
| 2. Geometry: polygon validation, cut-cell builder | done |
| 3. Physics: ideal gas, Rusanov, wall flux | done |
| 4. Solver: residual, time step, forward Euler | done |
| 5. Run interface: JSON, CLI, VTK/CSV | done |
| 6. Verification and docs | done |
| Extension: cell merging, solid force, NACA airfoil example | done |

## Dependencies

- CMake ≥ 3.20, a C++20 compiler (tested: GCC 13.3, Clang)
- Boost.Geometry headers: `sudo apt install libboost-dev`
- nlohmann_json: `sudo apt install nlohmann-json3-dev`

Dependencies are found with `find_package`; nothing is downloaded during configuration.
For a non-system install, pass `-DCMAKE_PREFIX_PATH=<prefix>`.

## Build and test

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
ctest --test-dir build --output-on-failure
```

API documentation (needs Doxygen): `cmake --build build --target docs`, then open
`build/docs/html/index.html`.

## Running

```sh
./build/cfd_playground run examples/uniform/uniform.json          # uniform flow, no solid
./build/cfd_playground run examples/sod_shock_tube/sod_shock_tube.json   # Sod tube, x_split on a grid face
./build/cfd_playground run examples/obstacle/obstacle.json         # flow past a stationary rectangle
./build/cfd_playground run examples/naca0012/naca0012.json         # NACA 0012, Mach 0.4, α = 4° (~1 min in Release)
./build/cfd_playground run examples/obstacle/obstacle.json --output-dir /tmp/obstacle
./build/cfd_playground --help
```

Output goes to `output.directory`, resolved against the config file's directory
(`examples/<name>/out/`): `snapshot_NNNNNN.vtu` (initial, every `write_every` steps,
final), `run.pvd` (open this in ParaView) and `diagnostics.csv`
(`step,time,dt,min_density,min_pressure,total_mass,force_x,force_y`; the force is the
gas pressure on the solid, `Σ_walls p* n A`, with `n` pointing into the solid). Cell fields: `density`,
`velocity`, `pressure`, `total_energy_density`, `fluid_fraction`, `cell_id`, `cell_kind`.
Exit status: 0 success, 1 invalid configuration or failed run, 2 usage error.

With a multi-configuration generator (Visual Studio) the executable is in
`build/<Config>/cfd_playground.exe`.

Configuration (schema_version 1): see `examples/`. Unknown keys and unknown solver,
flux, integrator, boundary or initial-condition names are rejected with the JSON path
of the entry. `gas.gamma` defaults to 1.4 and `time.cfl` to 0.4 (must be in (0, 1]).
`mesh.merge_threshold` (default 0 = off, must be in [0, 1)) enables cell merging,
see below. Initial conditions: `uniform` (`rho`, `velocity`, `pressure`) and `riemann_x`
(`x_split`, `left`, `right`), evaluated at the cell's fluid centroid.

Sanitizers (GCC/Clang): add `-DCFD_ENABLE_SANITIZERS=ON` (AddressSanitizer + UndefinedBehaviorSanitizer).

## Continuous integration

GitHub Actions (`.github/workflows/ci.yml`) runs on every push to `main` and on pull requests:

- build and test with GCC and Clang, Debug and Release, warnings as errors (`-DCFD_WARNINGS_AS_ERRORS=ON`);
- Clang with AddressSanitizer + UndefinedBehaviorSanitizer;
- Doxygen with `-DCFD_DOCS_FAIL_ON_WARNINGS=ON`; the HTML is uploaded as the `api-docs` artifact.

## Layout

```
core/include/cfd/core/   one header per class:
  types.hpp       IDs, Vec2, Polygon, vector helpers
  measures.hpp    polygon area/centroid, segment measures
  node.hpp, cell.hpp, face.hpp, condition.hpp   entities (+ CellKind, FaceKind)
  model_part.hpp, model.hpp, cell_field.hpp
geometry/include/cfd/geometry/   cfd::geometry — polygon validation, subtraction (Boost.Geometry)
finite_volume/include/cfd/fv/    cfd::fv — CartesianGrid, GridCellMap, CutCellBuilder,
                                 boundary tags, closure check
io/include/cfd/io/               cfd::io — RunConfig, JSON loader, VTK (.vtu/.pvd) and
                                 diagnostics.csv writers
cli/                             cfd_playground executable (run driver)
examples/<name>/                 config, README with figures (uniform, sod_shock_tube, obstacle, naca0012)
tools/                           check_vtu.py (sanity checks), plot_vtu.py (PNG of a field),
                                 naca_airfoil.py (profile generator), plot_airfoil.py,
                                 plot_examples.py (figures of the example READMEs)
fluid_dynamics/include/cfd/fluid/  cfd::fluid — Conserved/Primitive states, ideal-gas
                                 conversions and admissibility, normal/Rusanov/slip-wall
                                 fluxes, InadmissibleState exception, BoundarySettings,
                                 FluidSolution, CompressibleEulerSolver
tests/    CTest executables with a small header-only check harness
```

## Model-part rules (as implemented)

- Entities are created only on a root part and only before `FreezeTopology()`.
  Freezing checks that every outer/embedded face has exactly one condition.
- `Add*` on submodel parts requires frozen topology, is idempotent, propagates to
  ancestors and applies closure: cell → faces + nodes, face → nodes,
  condition → face + nodes (never adjacent cells).
- Getters on a subpart check membership. Errors: `std::invalid_argument` (bad input),
  `std::out_of_range` (unknown/non-member ID), `std::logic_error` (wrong state).

## Cut-cell mesh (supported geometry)

- No solid, or one simple polygon (either orientation). The polygon may extend beyond
  the domain: it is clipped, so a ramp or a step can sit on an outer side, and the
  covered parts of the outer sides get no faces. No vertex may lie on the domain
  boundary, and the solid may not cover the whole domain.
- Per background square the fluid region `C_i \ Ω_s` must be one piece without holes
  or self-touching points, and each shared grid edge may carry at most one open
  interval. Walls lying on grid edges are supported and counted once (owned by the
  fluid side). Everything else is rejected with the square index and the reason.
- Tolerance: `max(1e-10 · min(dx, dy), 1000 · ε · L)` (L = largest absolute domain
  coordinate). Vertices within the tolerance are merged, and snapped onto grid lines.
  Fluid pieces thinner than the tolerance are treated as round-off and dropped; a
  cell whose area changes by more than `1e-8 · dx · dy` after merging is rejected.
- Every cell is checked for closure (`|Σ A n| ≤ 1e-12 (dx + dy)`) before any entity is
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

## Solver (as implemented)

- Residual `R_i = Σ A_f F_f` with each internal face evaluated once (owner `+=`,
  neighbour `-=`); transmissive faces use the physical flux of the interior state,
  slip walls (outer `slip_wall` and every `solid_wall` face) the reflected-state flux.
- `EstimateDt` returns `CFL · min_i V_i / Σ_e A_e λ_e` over all faces of each cell and
  reports the limiting cell; the caller clips to the end time.
- `Advance` evaluates the residual once, then tries `dt, dt/2, …` (at most 12
  halvings) until every trial state is finite with `ρ > 0`, `p > 0`. Only an accepted
  update is committed. A nonphysical slip-wall pressure stops the step with an error.
- Rest-state test tolerance: every conserved component stays within `1e-12` of the
  initial value over 50 steps (oblique, grid-aligned and circular solids).

## Verification

`ctest` runs 26 tests: unit tests per module, the three examples through the CLI,
checks of their output (`tools/check_vtu.py`) and the error paths of the CLI.
`test_verification` prints the numbers below (Release, GCC 13.3):

**Exact Riemann solver** — star pressure, velocity and densities of Toro's five test
problems (table 4.3) to the published digits.

**Sod tube embedded in the 2D grid** (n × 2 cells, slip top/bottom, t = 0.2, CFL 0.4),
L1 density error per unit length against the exact solution:

| n | L1 error | observed order |
|---|---|---|
| 100 | 2.617e-2 | — |
| 200 | 1.785e-2 | 0.55 |
| 400 | 1.169e-2 | 0.61 |
| 800 | 7.525e-3 | 0.64 |

The order approaches the ~0.5–1 expected for a first-order scheme with a shock and a
contact discontinuity; the y velocity stays below 1e-12.

**Polygonal cylinder translated by fractions of a cell** (48-gon, r = 0.153, 80 × 40
grid, Mach 0.3 impulsive start, slip top/bottom, t = 0.3):

| shift | cut cells | fluid area error | F_x on the cylinder | F_y | mass balance error |
|---|---|---|---|---|---|
| 0 | 52 | 1.3e-13 | 0.071208 | 6e-17 | 1.3e-13 |
| 0.3 h | 50 | 1.3e-13 | 0.071192 | 5e-17 | 1.2e-13 |
| 0.7 h | 50 | 1.3e-13 | 0.071211 | 8e-18 | 1.2e-13 |

**Oblique shock on a 10° ramp** (Mach 2, `cfd::fluid::ObliqueShock` gives β = 39.31°,
p₂/p₁ = 1.7066, ρ₂/ρ₁ = 1.4584, M₂ = 1.6405): the steady state on two grids, averaged
behind the shock, must be within 5 % of theory and clearly closer on the finer grid;
the fitted shock angle must be within 1°. See
[examples/oblique_shock](examples/oblique_shock/README.md) for the full-size case.

**Other solver checks**: the worked one-step regression (regular and cut cell), rest
state preserved to 1e-12 around oblique, grid-aligned and circular solids, mass and
energy conserved to 1e-14 in a closed box, and the global flux balance.

Inspect results: `python3 tools/check_vtu.py out/obstacle/snapshot_000479.vtu`,
`python3 tools/plot_vtu.py <file.vtu> pressure.png --field pressure --edges`
(needs matplotlib), or open `run.pvd` in ParaView.

## Examples

Each example folder holds the config, a README explaining the setup and the physics,
and figures of the results:

| Example | Shows |
|---|---|
| [uniform](examples/uniform/README.md) | Uniform flow stays exactly uniform (free-stream preservation) |
| [sod_shock_tube](examples/sod_shock_tube/README.md) | Shock, contact and rarefaction against the exact solution; convergence |
| [obstacle](examples/obstacle/README.md) | Cut cells, slip walls and wave propagation around a rectangle; force on the solid |
| [naca0012](examples/naca0012/README.md) | NACA 0012 at Mach 0.4, α = 4° with cell merging; surface Cp, lift and drag |
| [oblique_shock](examples/oblique_shock/README.md) | Mach 2 flow over a 10° ramp against exact oblique-shock theory; grid convergence |

Regenerate the figures after running the examples: `python3 tools/plot_examples.py`
(needs matplotlib). `tools/naca_airfoil.py` writes other NACA 4-digit profiles into a
config.

## Known limitations

- Physics: inviscid, first order (constant reconstruction, Rusanov, forward Euler);
  results are diffusive. No characteristic inflow/outflow conditions: outer sides are
  `transmissive` (may reflect waves) or `slip_wall`.
- Slip-wall pressure `p*` is approximate; for flow leaving a wall faster than about
  `c/γ` it becomes negative and the run stops (impulsive starts above roughly Mach 0.7
  past blunt bodies).
- Geometry: one simple polygon (it may extend beyond the domain). A square whose fluid part is
  split into pieces is rejected, so solids thinner than about two cells (sharp trailing
  edges) need a blunt end. A vertex exactly on a grid line can create a pinch point and
  is rejected; shift the polygon slightly.
- Without `mesh.merge_threshold`, small cut cells limit the global time step; the CLI
  warns when the limiting cell has a fluid fraction below 0.1.
- Single-threaded; ASCII VTK output.

## Deviations from the specification

- CMake targets are named `cfd_core`, … with aliases `cfd::core`, … instead of bare
  `core`, to avoid name clashes when embedded in another project.
- `Add*` requires frozen topology, so cell closure always sees the final face list
  (the spec says to populate subparts after topology is complete).
- Additions beyond the API outline: `ModelPart::FreezeTopology`, `IsTopologyFrozen`,
  `FullName`, `IsRoot`, `Has*`, `HasSubModelPart`; `Model::HasModelPart`;
  `Cell::GridIndex`; `CellField::IndexOf/IdAt/Size/Values` and an initial value.
- `CellField<T>` lives in `core` (it depends only on `ModelPart`).
- `CutCellBuilder::Build` is `const`; the builder stores a copy of the grid.
  Additions: `CutCellBuilder::Tolerance`, `CartesianGrid::XLine/YLine/SquareArea`,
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
- The solid polygon may extend beyond the domain (the spec requires it strictly
  inside); this allows ramps and steps on an outer side.
- Extensions beyond v0.2: cell merging (`mesh.merge_threshold`, off by default), the
  solid force columns in `diagnostics.csv`, the NACA 0012 example and
  `tools/naca_airfoil.py`, `tools/plot_airfoil.py`, `tools/plot_examples.py`, and a
  folder per example with its own README and figures.
- Points in `.vtu` files are shared between cells (one per node) instead of duplicated.
- Verification additions: `cfd::fluid::ExactRiemannSolver` (Toro's exact solver),
  `cfd::fluid::ObliqueShock` (θ-β-M relation) and
  the Python tools in `tools/`.
- Interval end points on grid edges are inserted into the cell polygons as collinear
  vertices, so every face's nodes are vertices of the polygons of its cells.
