#pragma once
/// @file
/// @brief Discrete divergence, two-point pressure Laplacian and projection.

#include <cstddef>
#include <span>

#include "cfd/core/types.hpp"
#include "cfd/fluid/incompressible/conjugate_gradient.hpp"
#include "cfd/fluid/incompressible/projection_geometry.hpp"
#include "cfd/fluid/incompressible/sparse_matrix.hpp"

namespace cfd::fluid::incompressible {

/// @brief Outcome of PressureProjection::Project().
struct ProjectionResult {
    std::size_t iterations;       ///< Conjugate-gradient iterations.
    double residual;              ///< Final relative residual of the pressure system.
    double max_divergence_before;  ///< max_i |(1/V_i) Σ_f A_f q_f| before the projection.
    double max_divergence_after;   ///< The same after the projection.
};

/// @brief Compatible divergence and gradient operators on the faces of a
///        ProjectionGeometry, and the projection of face velocities onto
///        discretely divergence-free ones.
///
/// Operators (all arrays in `CellIds()` / `FaceIds()` order):
/// - divergence `D_i = Σ_f A_f q_f^out`, with q_f^out = ±q_f the face velocity
///   out of cell i (Divergence() returns D_i / V_i);
/// - face gradient `g_f = (p_N − p_O)/d_f` on internal faces, 0 on walls;
/// - pressure matrix `(M p)_i = Σ_f (A_f/d_f)(p_i − p_nb)` over internal faces:
///   symmetric, positive semidefinite, with one constant null vector per
///   connected region. It is minus the divergence of the face gradient, so the
///   projection `q_f ← q_f − s g_f` with `M p = −D/s` makes every D_i zero;
/// - cell gradient `G_i = (1/V_i) Σ_f A_f (x_f − x_i) g_f^out`: the cell
///   reconstruction of the face gradients, so correcting cell velocities with
///   −s G_i is consistent with the face correction. It is exact for linear
///   pressure on regular cells away from walls; wall faces contribute 0.
///
/// Pressure gauge: before each solve, the mean of the right-hand side is
/// removed in every region (solvability); afterwards the area-weighted mean
/// pressure of every region is set to 0.
class PressureProjection {
public:
    /// @brief Assemble the pressure matrix of `geometry` (which must outlive this object).
    /// @param geometry Checked face geometry.
    /// @param tolerance Relative residual of the pressure solve.
    /// @param max_iterations Conjugate-gradient limit (0: 2 × cells + 100).
    /// @throws std::invalid_argument for a non-positive tolerance.
    explicit PressureProjection(const ProjectionGeometry& geometry, double tolerance = 1e-10,
                                std::size_t max_iterations = 0);

    /// @brief Divergence per unit area, (1/V_i) Σ_f A_f q_f^out, of face velocities `q`.
    void Divergence(std::span<const double> q, std::span<double> div) const;
    /// @brief max_i |Divergence(q)_i|.
    double MaxDivergence(std::span<const double> q) const;
    /// @brief Face gradients g_f of cell values `p`.
    void FaceGradient(std::span<const double> p, std::span<double> g) const;
    /// @brief Cell gradients G_i of cell values `p`.
    void CellGradient(std::span<const double> p, std::span<Vec2> G) const;

    /// @brief Solve `M p = rhs` with the region gauge, starting from `p`.
    /// @param rhs Right-hand side in `CellIds()` order.
    /// @param p Initial guess; returns the gauged solution.
    /// @param reference_norm Scale of a meaningful right-hand side (see conjugate_gradient()).
    /// @return The conjugate-gradient outcome (after removing the mean of
    ///         `rhs` in each region).
    /// @throws SolverFailure if the solve does not converge.
    CgResult SolvePressure(std::span<const double> rhs, std::span<double> p, double reference_norm = 0.0) const;

    /// @brief Project face velocities `q` (boundary entries are kept) onto
    ///        discretely divergence-free ones: solve `M p = −D/s`, then
    ///        `q_f ← q_f − s g_f`. `pressure` is the initial guess and returns p.
    ///        The solve converges when the residual is below the tolerance
    ///        relative to the cell flux magnitudes Σ_f A_f |q_f| / s, so an
    ///        already divergence-free field needs no iteration.
    /// @param q Face velocities in `FaceIds()` order; returns the projected ones.
    /// @param scale s = dt/ρ (> 0).
    /// @param pressure Initial guess in `CellIds()` order; returns the pressure.
    /// @throws std::invalid_argument for a non-positive scale or if the
    ///         boundary flux of a region does not cancel (no solution exists).
    /// @throws SolverFailure if the pressure solve does not converge; `q` and
    ///         `pressure` are then unchanged.
    ProjectionResult Project(std::span<double> q, double scale, std::span<double> pressure) const;

    /// @brief The pressure matrix M.
    const SparseMatrix& Matrix() const noexcept { return matrix_; }
    /// @brief The geometry.
    const ProjectionGeometry& Geometry() const noexcept { return *geometry_; }

private:
    const ProjectionGeometry* geometry_;
    SparseMatrix matrix_;
    double tolerance_;
    std::size_t max_iterations_;
};

}  // namespace cfd::fluid::incompressible
