# VoluFlux — notes for Claude

- Implements "CFD Playground implementation specification v0.2" stage by stage (§10.1). Status table in README.md.
- Work one stage at a time, stop for review, commit per stage, push only when asked. Keep token use low:
  read only the spec section needed.
- Build: `cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Debug && cmake --build build && ctest --test-dir build --output-on-failure`
- Sanitizers: `-DCFD_ENABLE_SANITIZERS=ON` (use clang++). Builds must stay warning-free.
- Tests: tests/test_support.hpp (CHECK, CHECK_NEAR, CHECK_THROWS_WITH); shared meshes in tests/test_meshes.hpp.
- Record deviations from the spec in docs/design.md (README.md stays short: overview, quick start, links).
- One header per class. Doxygen comments on every public class/function (`--target docs` must stay warning-free).
