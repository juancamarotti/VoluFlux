# Incompressible solver

[Back to the README](../README.md)

Status: stage 1 of 3. The pressure projection (operators, pressure solve, gauge,
geometry checks) is implemented and tested; time stepping (stage 2) and the
command line, example and output (stage 3) follow.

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
| face gradient | `g_f = (p_N − p_O)/d_f`, `d_f = (x_N − x_O)·n_f` (projected centroid distance); 0 on walls |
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
`ProjectionGeometry`). Before the solve, the mean of `b` is removed in every
region (solvability); afterwards the area-weighted mean pressure of every region is
set to 0 (gauge). A region whose boundary flux does not cancel has no
divergence-free projection and is rejected. Convergence is measured relative to the
cell flux magnitudes, so an already divergence-free field needs no iterations. A
solve that does not converge throws `SolverFailure` and leaves the fields unchanged.

## Geometry checks and limitations

- The two-point gradient is the derivative along the centroid line; it equals the
  normal derivative only when that line is parallel to the face normal. Regular
  cells are orthogonal. Cut and merged cells are not: the normal gradient then has
  an error proportional to the tangential pressure variation, which is not
  corrected (no non-orthogonal correction yet), so accuracy next to embedded walls is
  reduced (about first order).
- `ProjectionGeometry` rejects, with the face and cell IDs, any internal face whose
  projected distance is not positive or whose centroid-line cosine is below a limit
  (default 0.1), and any boundary face whose centroid-to-wall distance is not
  positive. Measured cosines: about 0.72–0.77 at worst around a cylinder, with or
  without merging.
- Walls contribute no pressure gradient to the cell reconstruction, so the cell
  gradient in wall cells keeps only half of the wall-normal component (exact
  elsewhere for linear pressure). The face velocities, which carry the mass, are not
  affected.

## Verification (stage 1)

`tests/test_incompressible_projection.cpp`:

| Check | Result |
|---|---|
| face gradient of sin(2x) cos(3y), n = 16 → 64 | order 2.00 |
| interior cell gradient, same field | order 2.00 |
| Poisson solve with exact solution cos(πx) cos(πy) | order 1.99–2.00 |
| projection of a non-solenoidal field, 32 × 32 | max divergence 66 → 2e-8 (133 iterations) |
| projection around a cylinder, without / with merging | reduction by about 10 orders |
| two regions separated by a wall | zero mean pressure in each, divergence-free |
| failures | non-converging solve, permeable wall, invalid sizes, invalid geometry |
