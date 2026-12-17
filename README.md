# VoluFlux

2D cut-cell finite-volume CFD playground in C++20, following the *CFD Playground
implementation specification v0.2* (compressible Euler on a Cartesian grid with a
stationary embedded polygon).

## Status

| Stage (spec §10.1) | State |
|---|---|
| 1. Foundation: CMake, model/model parts/entities, CTest | done |
| 2. Geometry: polygon validation, cut-cell builder | — |
| 3. Physics: ideal gas, Rusanov, wall flux | — |
| 4. Solver: residual, time step, forward Euler | — |
| 5. Run interface: JSON, CLI, VTK/CSV | — |
| 6. Verification and docs | — |

## Dependencies

- CMake ≥ 3.20, a C++20 compiler (tested: GCC 13.3, Clang)
- Boost.Geometry headers (from stage 2): `sudo apt install libboost-dev`
- nlohmann_json (from stage 5): `sudo apt install nlohmann-json3-dev`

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

## Deviations from the specification

- CMake targets are named `cfd_core`, … with aliases `cfd::core`, … instead of bare
  `core`, to avoid name clashes when embedded in another project.
- `Add*` requires frozen topology, so cell closure always sees the final face list
  (the spec says to populate subparts after topology is complete).
- Additions beyond the API outline: `ModelPart::FreezeTopology`, `IsTopologyFrozen`,
  `FullName`, `IsRoot`, `Has*`, `HasSubModelPart`; `Model::HasModelPart`;
  `Cell::GridIndex`; `CellField::IndexOf/IdAt/Size/Values` and an initial value.
- `CellField<T>` lives in `core` (it depends only on `ModelPart`).
