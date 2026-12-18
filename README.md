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
| 6. Verification and docs | — |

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
./build/cfd_playground run examples/uniform.json          # uniform flow, no solid
./build/cfd_playground run examples/sod_shock_tube.json   # Sod tube, x_split on a grid face
./build/cfd_playground run examples/obstacle.json         # flow past a stationary rectangle
./build/cfd_playground run examples/obstacle.json --output-dir /tmp/obstacle
./build/cfd_playground --help
```

Output goes to `output.directory`, resolved against the config file's directory
(`examples/out/<name>/`): `snapshot_NNNNNN.vtu` (initial, every `write_every` steps,
final), `run.pvd` (open this in ParaView) and `diagnostics.csv`
(`step,time,dt,min_density,min_pressure,total_mass`). Cell fields: `density`,
`velocity`, `pressure`, `total_energy_density`, `fluid_fraction`, `cell_id`, `cell_kind`.
Exit status: 0 success, 1 invalid configuration or failed run, 2 usage error.

With a multi-configuration generator (Visual Studio) the executable is in
`build/<Config>/cfd_playground.exe`.

Configuration (schema_version 1): see `examples/`. Unknown keys and unknown solver,
flux, integrator, boundary or initial-condition names are rejected with the JSON path
of the entry. `gas.gamma` defaults to 1.4 and `time.cfl` to 0.4 (must be in (0, 1]).
Initial conditions: `uniform` (`rho`, `velocity`, `pressure`) and `riemann_x`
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
examples/                        uniform, sod_shock_tube, obstacle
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

- No solid, or one simple polygon (either orientation) strictly inside the domain.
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
- Points in `.vtu` files are shared between cells (one per node) instead of duplicated.
- Interval end points on grid edges are inserted into the cell polygons as collinear
  vertices, so every face's nodes are vertices of the polygons of its cells.
