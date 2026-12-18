# Verification

[Back to the README](../README.md)

`ctest` runs 26 tests: unit tests per module, the three examples through the CLI,
checks of their output (`tools/check_vtu.py`) and the error paths of the CLI.
`test_verification` prints the numbers below (Release, GCC 13.3):

**Exact Riemann solver** — star pressure, velocity and densities of Toro's five test
problems (table 4.3) to the published digits.

**Sod tube embedded in the 2D grid** (n × 2 cells, slip top/bottom, t = 0.2, CFL 0.4),
L1 density error per unit length against the exact solution:

| n | Rusanov L1 error | order | HLLC L1 error | order | HLLC / Rusanov |
|---|---|---|---|---|---|
| 100 | 2.617e-2 | — | 2.011e-2 | — | 77% |
| 200 | 1.785e-2 | 0.55 | 1.280e-2 | 0.65 | 72% |
| 400 | 1.169e-2 | 0.61 | 8.101e-3 | 0.66 | 69% |
| 800 | 7.525e-3 | 0.64 | 5.111e-3 | 0.67 | 68% |

The order approaches the ~0.5–1 expected for a first-order scheme with a shock and a
contact discontinuity; the y velocity stays below 1e-12. HLLC keeps the contact
sharper; the test requires it to be at least 20% more accurate on every grid.

**HLLC on the supersonic examples** (same grids as the examples, not part of CTest):

| Case | Quantity | Rusanov | HLLC |
|---|---|---|---|
| Oblique shock, dx = 0.01 | p₂/p₁ error behind the shock | −0.78% | −0.28% |
| | flow angle (exact 10°) | 9.79° | 9.93° |
| Bow shock, 25 cells/R | stagnation pressure vs pitot | −3.6% | −0.4% |
| | standoff vs Billig | +12.6% | +11.7% |

The HLLC bow shock is 2–3 cells thick instead of about 8.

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
[examples/oblique_shock](../examples/oblique_shock/README.md) for the full-size case.

**Bow shock on a cylinder** (Mach 3 from rest through a far-field inflow, upper half
with a symmetry plane, 10 and 20 cells per radius): the stagnation pressure must be
within 15 % of the exact pitot value (12.06) and clearly closer on the finer grid
(−11 % and −5 %); the shock standoff must be within 20 % of Billig's empirical
correlation (+9 % and +13 %). See
[examples/cylinder_bow_shock](../examples/cylinder_bow_shock/README.md).

**Other solver checks**: the worked one-step regression (regular and cut cell), rest
state preserved to 1e-12 around oblique, grid-aligned and circular solids, mass and
energy conserved to 1e-14 in a closed box, and the global flux balance.

Inspect results: `python3 tools/check_vtu.py examples/obstacle/out/snapshot_000479.vtu`,
`python3 tools/plot_vtu.py <file.vtu> pressure.png --field pressure --edges`
(needs matplotlib), or open `run.pvd` in ParaView.
