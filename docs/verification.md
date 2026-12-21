# Verification

[Back to the README](../README.md)

`ctest` runs 26 tests: unit tests per module, the three examples through the CLI,
checks of their output (`tools/check_vtu.py`) and the error paths of the CLI.
`test_verification` prints the numbers below (Release, GCC 13.3):

**Exact Riemann solver** — star pressure, velocity and densities of Toro's five test
problems (table 4.3) to the published digits.

**Sod tube embedded in the 2D grid** (n × 2 cells, slip top/bottom, t = 0.2, CFL 0.4),
L1 density error per unit length against the exact solution:

| n | Rusanov | order | HLLC | order | Rusanov, 2nd order | order |
|---|---|---|---|---|---|---|
| 100 | 2.617e-2 | — | 2.011e-2 (77%) | — | 6.634e-3 (25%) | — |
| 200 | 1.785e-2 | 0.55 | 1.280e-2 (72%) | 0.65 | 3.435e-3 (19%) | 0.95 |
| 400 | 1.169e-2 | 0.61 | 8.101e-3 (69%) | 0.66 | 1.845e-3 (16%) | 0.90 |
| 800 | 7.525e-3 | 0.64 | 5.111e-3 (68%) | 0.67 | 1.012e-3 (13%) | 0.87 |

Percentages are relative to first-order Rusanov on the same grid. "2nd order" is
`linear` reconstruction with `ssp_rk2`; with discontinuities the order stays below 1
for any scheme, but the error is 4–8× smaller.

The order approaches the ~0.5–1 expected for a first-order scheme with a shock and a
contact discontinuity; the y velocity stays below 1e-12. HLLC keeps the contact
sharper; the test requires HLLC and the second-order scheme to be at least 20% more
accurate than first-order Rusanov on every grid.

**Smooth density pulse** (Gaussian density bump advected at constant velocity and
pressure, an exact contact solution), L1 density error:

| Direction | Grids | 1st order: mean order | 2nd order: mean order |
|---|---|---|---|
| along x (n × 2) | 50 → 400 | 0.60 | **1.94** |
| diagonal (n × n) | 25 → 100 | 0.44 | **2.02** |

On stretched grids along x (growth 1.15, squares 4× smaller inside than outside, every
spacing halved each time) the second-order errors are 6.46e-3 / 1.45e-3 / 3.87e-4 on
69 / 135 / 268 squares: mean order **2.03**.

The test requires a mean order above 1.8 for the second-order scheme, on both kinds of grid. (First order
is still pre-asymptotic on this narrow pulse.)

**Gas against and away from a wall** (tube with a slip wall at x = 0, exact solution
of the wall Riemann problem, t = 0.25): moving into the wall at u = −2c, both wall
models give the same error (7.1e-2 → 3.5e-2 for n = 100 → 200). Moving away at
1.5c, the reflected model stops with a negative wall pressure; the exact model runs
and converges (3.6e-2 → 2.4e-2).

**HLLC on the supersonic examples** (same grids as the examples, not part of CTest):

| Case | Quantity | Rusanov | HLLC |
|---|---|---|---|
| Oblique shock, dx = 0.01 | p₂/p₁ error behind the shock | −0.78% | −0.28% |
| | flow angle (exact 10°) | 9.79° | 9.93° |
| Bow shock, 25 cells/R | stagnation pressure vs pitot | −3.6% | −0.4% |
| | standoff vs Billig | +12.6% | +11.7% |

The HLLC bow shock is 2–3 cells thick instead of about 8.

**Second order on the examples** (same grids as the examples, `linear` + `ssp_rk2` +
exact wall pressure, not part of CTest):

| Case | Quantity | 1st order | 2nd order |
|---|---|---|---|
| Oblique shock, n = 40 (test grid) | p₂/p₁ error | −3.6% | −0.09% |
| Bow shock, 25 cells/R | stagnation pressure vs pitot | −3.6% | −0.4% |
| | standoff vs Billig | +12.6% | +9.3% |
| NACA 0012, M 0.4, α 4°, t = 8 | Cd (inviscid: 0) | 0.117 | 0.053 |
| | Cl (thin-airfoil theory ≈ 0.48) | 0.31 | 0.42 |
| Obstacle, impulsive start at u = 1.0 | run | stops (p* < 0) | runs (exact wall alone suffices) |

A second-order step costs about 3× a first-order one.

**Polygonal cylinder translated by fractions of a cell** (48-gon, r = 0.153, 80 × 40
grid, Mach 0.3 impulsive start, slip top/bottom, t = 0.3):

| shift | cut cells | fluid area error | F_x on the cylinder | F_y | mass balance error |
|---|---|---|---|---|---|
| 0 | 52 | 1.3e-13 | 0.071208 | 6e-17 | 1.3e-13 |
| 0.3 h | 50 | 1.3e-13 | 0.071192 | 5e-17 | 1.2e-13 |
| 0.7 h | 50 | 1.3e-13 | 0.071211 | 8e-18 | 1.2e-13 |

**Oblique shock on a 10° ramp** (Mach 2, `cfd::fluid::compressible::ObliqueShock` gives β = 39.31°,
p₂/p₁ = 1.7066, ρ₂/ρ₁ = 1.4584, M₂ = 1.6405): the steady state on two grids, averaged
behind the shock, must be within 5 % of theory and clearly closer on the finer grid;
the fitted shock angle must be within 1°. The second-order scheme on the coarser grid
must halve the first-order pressure error and give β within 0.5°. See
[examples/compressible/oblique_shock](../examples/compressible/oblique_shock/README.md) for the full-size case.

**Bow shock on a cylinder** (Mach 3 from rest through a far-field inflow, upper half
with a symmetry plane, 10 and 20 cells per radius): the stagnation pressure must be
within 15 % of the exact pitot value (12.06) and clearly closer on the finer grid
(−11 % and −5 %); the shock standoff must be within 20 % of Billig's empirical
correlation (+9 % and +13 %). The second-order scheme (with the exact wall
pressure) on the coarser grid must reduce the stagnation-pressure error to below
0.7× the first-order one (−6.5 % against −11.3 %). See
[examples/compressible/cylinder_bow_shock](../examples/compressible/cylinder_bow_shock/README.md).

**Other solver checks**: the worked one-step regression (regular and cut cell), rest
state preserved to 1e-12 around oblique, grid-aligned and circular solids, mass and
energy conserved to 1e-14 in a closed box (both for four scheme combinations, with
and without cell merging), and the global flux balance.

Inspect results: `python3 tools/check_vtu.py examples/compressible/obstacle/out/snapshot_000479.vtu`,
`python3 tools/plot_vtu.py <file.vtu> pressure.png --field pressure --edges`
(needs matplotlib), or open `run.pvd` in ParaView.
