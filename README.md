<p align="center">
  <img src="docs/logo.svg" alt="VoluFlux" width="520">
</p>

<p align="center">
  Compressible flow around arbitrary shapes, on a Cartesian grid with cut cells.<br>
  2D today, 3D planned.<br>
  C++20 · finite volumes · Euler equations · ParaView output
</p>

<p align="center">
  <a href="https://github.com/juancamarotti/VoluFlux/actions/workflows/ci.yml"><img src="https://github.com/juancamarotti/VoluFlux/actions/workflows/ci.yml/badge.svg?branch=main" alt="CI"></a>
</p>

![Mach 2 flow over a 10° ramp: computed pressure and Mach number with the theoretical oblique shock](examples/oblique_shock/oblique_shock.png)

## What it does

- Solves the compressible **Euler equations** in 2D (ideal gas) with a finite-volume method
  and a choice of **Rusanov or HLLC** flux, **first or second order** in space and time.
- Places a **solid of any polygonal shape** (airfoil, ramp, obstacle) in a regular
  grid. Cells cut by the solid follow its exact outline, and very small ones are
  merged with a neighbour so they do not slow the run down.
- Runs from a **JSON file** and writes **ParaView** files plus a CSV log with the force
  on the solid.
- Is **verified** against exact solutions (shock tube, oblique shock) by tests that run
  on every push.

## Quick start

```sh
sudo apt install cmake ninja-build g++ libboost-dev nlohmann-json3-dev
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build                                       # 26 tests

./build/cfd_playground run examples/oblique_shock/oblique_shock.json
```

Then open `examples/oblique_shock/out/run.pvd` in ParaView.

## Setting up a case

A run is described by one JSON file. This one is flow past a rectangle in a channel:

```json
{
  "schema_version": 1,
  "application": "fluid_dynamics",
  "solver": {"type": "compressible_euler", "flux": "rusanov", "integrator": "forward_euler"},
  "mesh": {"nx": 40, "ny": 20, "dx": 0.025, "dy": 0.025, "origin": [0.0, 0.0]},
  "geometry": {"type": "polygon", "vertices": [[0.41, 0.16], [0.56, 0.16], [0.56, 0.34], [0.41, 0.34]]},
  "initial": {"type": "uniform", "rho": 1.0, "velocity": [0.5, 0.0], "pressure": 1.0},
  "boundaries": {"left": "transmissive", "right": "transmissive", "bottom": "slip_wall", "top": "slip_wall"},
  "time": {"end": 0.5},
  "output": {"directory": "out", "write_every": 25}
}
```

All keys are explained in [docs/usage.md](docs/usage.md).

## Examples

Each example folder has its config, a README explaining the physics, and figures.

| Example | What it shows |
|---|---|
| [uniform](examples/uniform/README.md) | A uniform flow stays exactly uniform |
| [sod_shock_tube](examples/sod_shock_tube/README.md) | Shock, contact and expansion against the exact solution |
| [obstacle](examples/obstacle/README.md) | Pressure waves and flow around a rectangle in a channel |
| [naca0012](examples/naca0012/README.md) | Subsonic airfoil at 4°: surface pressure, lift and drag |
| [oblique_shock](examples/oblique_shock/README.md) | Supersonic flow over a ramp against oblique-shock theory |
| [cylinder_bow_shock](examples/cylinder_bow_shock/README.md) | Mach 3 bow shock in front of a cylinder: stagnation pressure and standoff |

## Documentation

- [Usage](docs/usage.md): build options, command line, configuration keys, output files, tools
- [Design](docs/design.md): code layout, mesh and solver, limitations, deviations from the spec
- [Verification](docs/verification.md): what the tests check and the accuracy results
- API reference: `cmake --build build --target docs`, then open `build/docs/html/index.html`

## Limitations

Inviscid only (first order by default, optional limited second order), one solid polygon,
simple outer boundaries (transmissive, slip wall, fixed far-field state),
single-threaded. Details in
[docs/design.md](docs/design.md#known-limitations).

## Status

Implements the *CFD Playground implementation specification v0.2* (stages 1–6),
extended with cell merging, solids that extend beyond the domain, a far-field
boundary, HLLC, a second-order scheme, an exact wall pressure, the solid force, and the airfoil, oblique-shock and bow-shock examples.
