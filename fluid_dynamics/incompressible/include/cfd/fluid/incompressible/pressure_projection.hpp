#pragma once
/// @file
/// @brief Discrete divergence, two-point pressure Laplacian and projection.

#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "cfd/core/types.hpp"
#include "cfd/fluid/incompressible/conjugate_gradient.hpp"
#include "cfd/fluid/incompressible/incompressible_options.hpp"
#include "cfd/fluid/incompressible/preconditioner.hpp"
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
/// - cell gradient G_i: weighted least squares over the face neighbours (and
///   fixed-pressure faces), exact for linear pressure on every cell.
///
/// Fixed-pressure (outflow) faces: g_f = (p_b − p_O)/d_f with the boundary
/// pressure p_b, so M gets A_f/d_f on the owner's diagonal and the right-hand
/// side A_f p_b/d_f. Other boundary faces have g_f = 0.
///
/// Pressure gauge, only in regions without a fixed-pressure face: before each
/// solve, the mean of the right-hand side is removed in the region
/// (solvability); afterwards its area-weighted mean pressure is set to 0.
class PressureProjection {
public:
    /// @brief Assemble the pressure matrix of `geometry` (which must outlive this object).
    /// @param geometry Checked face geometry.
    /// @param tolerance Relative residual of the pressure solve.
    /// @param max_iterations Conjugate-gradient limit (0: 2 × cells + 100).
    /// @param boundary_pressure Per face (`FaceIds()` order): the fixed pressure
    ///        of an outflow face, NaN elsewhere. Empty: no fixed-pressure faces.
    /// @param preconditioner Preconditioner of the pressure solve.
    /// @throws std::invalid_argument for a non-positive tolerance or a
    ///         boundary_pressure of the wrong size or on an internal face.
    explicit PressureProjection(const ProjectionGeometry& geometry, double tolerance = 1e-10,
                                std::size_t max_iterations = 0, std::vector<double> boundary_pressure = {},
                                IncompressibleOptions::PressurePreconditioner preconditioner =
                                    IncompressibleOptions::PressurePreconditioner::Multigrid);

    /// @brief Divergence per unit area, (1/V_i) Σ_f A_f q_f^out, of face velocities `q`.
    void Divergence(std::span<const double> q, std::span<double> div) const;
    /// @brief max_i |Divergence(q)_i|.
    double MaxDivergence(std::span<const double> q) const;
    /// @brief Face gradients g_f of cell values `p`.
    /// @param p Cell values.
    /// @param g Returns the face gradients.
    /// @param homogeneous Use p_b = 0 on fixed-pressure faces.
    void FaceGradient(std::span<const double> p, std::span<double> g, bool homogeneous = false) const;
    /// @brief Cell gradients G_i of cell values `p`.
    /// @param p Cell values.
    /// @param G Returns the cell gradients.
    /// @param homogeneous Use p_b = 0 on fixed-pressure faces.
    void CellGradient(std::span<const double> p, std::span<Vec2> G, bool homogeneous = false) const;
    /// @brief Cell gradient G_i of one cell, see CellGradient(); sizes are not checked.
    /// @param i Dense cell index.
    /// @param p Cell values.
    /// @param homogeneous Use p_b = 0 on fixed-pressure faces.
    Vec2 GradientOf(std::size_t i, std::span<const double> p, bool homogeneous = false) const;
    /// @brief True if the face at dense index `k` has a fixed pressure.
    bool FixedPressure(std::size_t k) const { return fixed_[k]; }
    /// @brief True if region `r` has a fixed-pressure face (no gauge).
    bool OpenRegion(std::size_t r) const { return open_[r]; }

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
    /// @param homogeneous Use p_b = 0 on fixed-pressure faces (a pseudo-pressure,
    ///        as for the initial projection).
    /// @throws std::invalid_argument for a non-positive scale or if the
    ///         boundary flux of a region without a fixed-pressure face does not
    ///         cancel (no solution exists).
    /// @throws SolverFailure if the pressure solve does not converge; `q` and
    ///         `pressure` are then unchanged.
    ProjectionResult Project(std::span<double> q, double scale, std::span<double> pressure,
                             bool homogeneous = false) const;

    /// @brief The pressure matrix M.
    const SparseMatrix& Matrix() const noexcept { return matrix_; }
    /// @brief The geometry.
    const ProjectionGeometry& Geometry() const noexcept { return *geometry_; }

private:
    const ProjectionGeometry* geometry_;
    std::vector<double> boundary_pressure_;  ///< Per face; NaN where not fixed.
    std::vector<bool> fixed_;                 ///< Per face: fixed pressure.
    std::vector<bool> open_;                  ///< Per region: has a fixed-pressure face.
    SparseMatrix matrix_;
    std::unique_ptr<const Preconditioner> preconditioner_;
    double tolerance_;
    std::size_t max_iterations_;
};

}  // namespace cfd::fluid::incompressible
