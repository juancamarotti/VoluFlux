# Using VoluFlux

[Back to the README](../README.md)

## Build

Dependencies: CMake ≥ 3.20, a C++20 compiler (tested: GCC 13.3, Clang), the Boost.Geometry
headers (`libboost-dev`) and nlohmann_json (`nlohmann-json3-dev`). They are found with
`find_package`; nothing is downloaded. For a non-system install, pass
`-DCMAKE_PREFIX_PATH=<prefix>`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build -j 8 --output-on-failure
```

| CMake option | Default | Effect |
|---|---|---|
| `CFD_BUILD_TESTS` | ON | Build the CTest executables |
| `CFD_ENABLE_SANITIZERS` | OFF | AddressSanitizer + UndefinedBehaviorSanitizer (GCC/Clang) |
| `CFD_ENABLE_OPENMP` | ON | Run the solver loops on several threads if the compiler has OpenMP (Clang: package `libomp-dev`) |
| `CFD_WARNINGS_AS_ERRORS` | OFF | `-Werror` (on in CI) |
| `CFD_DOCS_FAIL_ON_WARNINGS` | OFF | Doxygen warnings fail the `docs` target (on in CI) |

API documentation (needs Doxygen): `cmake --build build --target docs`, then open
`build/docs/html/index.html`.

## Command line

```sh
./build/cfd_playground run <config.json> [--output-dir <dir>] [--threads <n>] [--continue]
./build/cfd_playground --help
```

`--output-dir` overrides the configured output directory. `--threads` sets the number
of threads (default: `OMP_NUM_THREADS` if set, otherwise up to 8). It changes the speed
but not the results: the output is identical for every number of threads. Loops over
fewer than 2048 cells or faces use one thread, so small grids gain nothing. Exit status: 0 success, 1
invalid configuration or failed run, 2 usage error. With a multi-configuration
generator (Visual Studio) the executable is in `build/<Config>/cfd_playground.exe`.

With every snapshot the complete state is saved in `checkpoint.bin`. Ctrl+C (or
`SIGTERM`) ends the run after the current step and saves the state; a second Ctrl+C ends
it at once. `--continue` resumes from `checkpoint.bin` in the output directory and gives
exactly the output of an uninterrupted run. Grid, solid and solver type must be the same;
the end time may be later.

## Configuration

A JSON file with `schema_version` 1. The example folders hold complete configs.
Unknown keys and unknown names are rejected with the JSON path of the entry, e.g.
`solver.flux: unknown value 'roe' (expected: rusanov, hllc)`.

| Key | Meaning |
|---|---|
| `solver` | `type`: `compressible_euler` or `incompressible_navier_stokes` (keys of the latter in "Incompressible runs" below). Compressible: `flux`: `rusanov` or `hllc`; `integrator`: `forward_euler` or `ssp_rk2`; optional `reconstruction`: `constant` (default) or `linear` (needs `ssp_rk2`); optional `wall_pressure`: `reflected` (default) or `exact`. Second order: `"reconstruction": "linear", "integrator": "ssp_rk2", "wall_pressure": "exact"` |
| `mesh` | `nx`, `ny` (squares), `dx`, `dy`, `origin` [x, y]; optional `merge_threshold` in [0, 1) (default 0 = no cell merging, 0.5 recommended for curved solids). Or a stretched grid, see below |
| `geometry` | `null`, or `{"type": "polygon", "vertices": [[x, y], ...]}`: one simple polygon, either orientation, may extend beyond the domain |
| `gas` | optional `gamma` (default 1.4) |
| `initial` | `uniform` (`rho`, `velocity`, `pressure`) or `riemann_x` (`x_split`, `left`, `right`), evaluated at each cell's fluid centroid |
| `boundaries` | `left`, `right`, `bottom`, `top`: `transmissive`, `slip_wall`, `farfield` or `characteristic`. Solid walls are always slip walls. `farfield` and `characteristic` sides need `boundaries.farfield` = {`rho`, `velocity`, `pressure`}, the free-stream state. Use `characteristic` for subsonic far fields (airfoils), `farfield` for supersonic inflow |
| `time` | `end`; optional `cfl` in (0, 1] (default 0.4) |
| `output` | `directory` (relative to the config file), `write_every` (steps) |
| `editor` | optional, ignored by the solver: the [GUI](../gui/README.md) stores the shape of the solid here |

### Stretched grids

Instead of `nx`, `ny`, `dx`, `dy` and `origin`, `mesh` can describe each direction, with
small squares only where they are needed:

```json
"mesh": {
  "x": {"from": 0, "to": 2.2, "size": 0.0025, "growth": 1.05, "max_size": 0.015, "fine": [[0.13, 0.35]]},
  "y": {"from": 0, "to": 0.41, "size": 0.0025, "growth": 1.05, "max_size": 0.01,
        "fine": [[0, 0], [0.13, 0.27], [0.41, 0.41]]},
  "merge_threshold": 0.5
}
```

| Key | Meaning |
|---|---|
| `from`, `to` | the ends of the domain |
| `size` | largest square in the fine places |
| `fine` | optional list of [begin, end]; equal ends mean one place, such as a wall. Without it all squares have (at most) `size` |
| `growth` | largest ratio of neighbouring squares, > 1 (default 1.1; 1.05–1.2 is usual) |
| `max_size` | largest square anywhere; needed with `fine` |

### Incompressible runs

With `"solver": {"type": "incompressible_navier_stokes", ...}` the sections `mesh`,
`geometry`, `time` and `output` are the same; the others differ:

| Key | Meaning |
|---|---|
| `solver` | `density` (> 0), `viscosity` (kinematic, ≥ 0); optional `convection`: `upwind` (default) or `linear` (second order, needs `ssp_rk2`); optional `integrator`: `forward_euler` (default) or `ssp_rk2`; optional `pressure_tolerance` (default 1e-10, relative) and `max_pressure_iterations` (default: 2 × cells + 100); optional `preconditioner` of the pressure solve: `multigrid` (default) or `incomplete_cholesky`; optional `turbulence`: `none` (default) or `spalart_allmaras`, see below; optional `inflow_turbulence` (ν̃/ν of the entering and initial fluid, > 0, default 3). Second order: `"convection": "linear", "integrator": "ssp_rk2"` |
| `initial` | `{"type": "uniform", "velocity": [u, v]}`; it is projected to be divergence-free before the first step |
| `boundaries` | `left`, `right`, `bottom`, `top`: `no_slip_wall`; `{"type": "moving_wall", "velocity": [u, v]}` (velocity along the wall; a normal component is rejected); `{"type": "inflow", "velocity": [u, v]}` (prescribed velocity; with `"profile": "parabolic"` a parabola along the side, peak `velocity` in the middle and zero at both ends); `outflow` or `{"type": "outflow", "pressure": p}` (prescribed pressure, default 0; velocity leaves with zero gradient). A region without an outflow needs zero net inflow. The solid is a stationary no-slip wall |
| `gas` | not allowed |

Example: [examples/incompressible/lid_driven_cavity](../examples/incompressible/lid_driven_cavity/README.md).

## Output

In the output directory:

- `snapshot_NNNNNN.vtu`: the initial state, every `write_every` steps and the final
  state. Cell fields: `density`, `velocity`, `pressure`, `total_energy_density`,
  `fluid_fraction` (cell area / square area; above 1 for merged cells), `cell_id`,
  `cell_kind` (0 regular, 1 cut).
  Incompressible runs write `velocity`, `pressure`, `divergence` (per unit area, from
  the face velocities) and the same cell information.
- `checkpoint.bin`: the state at the last snapshot, for `--continue`.
- `run.pvd`: open this in ParaView to step through the snapshots.
- `diagnostics.csv`: `step,time,dt,min_density,min_pressure,total_mass,force_x,force_y`.
  The force is the gas pressure on the solid, `Σ_walls p* n A`, with `n` pointing into
  the solid. Incompressible runs:
  `step,time,dt,pressure_iterations,pressure_residual,max_divergence,kinetic_energy,pressure_force_x,pressure_force_y,viscous_force_x,viscous_force_y`
  (pressure and viscous force on the solid).

## Tools (Python, `tools/`)

| Script | Purpose |
|---|---|
| `check_vtu.py` | Sanity checks of a snapshot (polygons, fractions, finite fields, total area) |
| `plot_vtu.py` | PNG of one field of a snapshot |
| `plot_examples.py` | Figures of the example READMEs (run the examples first) |
| `naca_airfoil.py` | Writes a NACA 4-digit profile into a config |
| `plot_airfoil.py` | Fields, surface Cp and Cl/Cd history of an airfoil run |
| `plot_cylinder.py` | Force coefficients, Strouhal number and figures of the cylinder example |
| `plot_cavity.py` | Flow and centre-line figures of the lid-driven cavity against Ghia et al. |

The plotting scripts need matplotlib.

## Continuous integration

GitHub Actions (`.github/workflows/ci.yml`) runs on every push to `main` and on pull
requests: GCC and Clang in Debug and Release with warnings as errors, Clang with
AddressSanitizer + UndefinedBehaviorSanitizer, and Doxygen with warnings as errors
(the HTML is uploaded as the `api-docs` artifact).
