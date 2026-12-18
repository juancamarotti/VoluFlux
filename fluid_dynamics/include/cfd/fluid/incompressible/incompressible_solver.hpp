#pragma once
/// @file
/// @brief Projection solver for the incompressible Navier-Stokes equations.

#include <cstddef>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/incompressible/incompressible_options.hpp"
#include "cfd/fluid/incompressible/incompressible_solution.hpp"
#include "cfd/fluid/incompressible/pressure_projection.hpp"
#include "cfd/fluid/incompressible/projection_geometry.hpp"
#include "cfd/fluid/incompressible/wall_velocities.hpp"

namespace cfd::fluid::incompressible {

/// @brief Outcome of IncompressibleSolver::Advance().
struct IncompressibleStepResult {
    double dt;                        ///< Step taken.
    std::size_t pressure_iterations;  ///< Conjugate-gradient iterations.
    double pressure_residual;         ///< Final relative residual of the pressure solve.
    double predicted_divergence;      ///< max_i |D_i|/V_i of the predicted face velocities.
    double max_divergence;            ///< max_i |D_i|/V_i after the projection.
};

/// @brief Explicit projection (Chorin) method for constant-density flow on a
///        cut-cell mesh whose boundaries are all no-slip, impermeable walls.
///
/// One step of size dt, with s = dt/ρ:
/// - A. predictor `u*_i = u_i + dt/V_i [−Σ_f A_f q_f u_up + ν Σ_f A_f (u_nb − u_i)/d_f]`:
///   upwind convection by the face velocities q_f (zero on walls) and two-point
///   viscous fluxes; on a wall face u_nb is the wall velocity and d_f the
///   centroid-to-wall distance;
/// - B. predicted face velocities `q*_f = (w_O u*_O + w_N u*_N)·n_f`, weights from
///   the projected distances of the two centroids to the face; walls keep u_w·n = 0;
/// - C. pressure `M p = −(ρ/dt) D(q*)` (PressureProjection, region gauge);
/// - D. faces `q_f = q*_f − s (p_N − p_O)/d_f`;
/// - E. cells `u_i = u*_i − s G_i(p)` with the consistent cell gradient;
/// - F. mass check in every cell (IncompressibleOptions::mass_tolerance).
/// The pressure is the full pressure of the step, gauged to zero mean in each
/// connected region. Every step works on copies: a failure leaves the
/// solution unchanged.
class IncompressibleSolver {
public:
    /// @brief Prepare the solver for `fluid` (which must outlive it).
    /// @throws std::invalid_argument for a non-positive density, a negative or
    ///         non-finite viscosity, invalid geometry (ProjectionGeometry), a
    ///         boundary tag without wall velocity, a wall velocity with a normal
    ///         component on any of its faces, or a moving embedded wall.
    IncompressibleSolver(const ModelPart& fluid, const WallVelocities& walls, const IncompressibleOptions& options);

    /// @brief Set the face velocities from the cell velocities (interpolated,
    ///        walls u_w·n) and project them, so the run starts from a discretely
    ///        divergence-free field; the cell velocities get the consistent
    ///        correction and the pressure is reset to 0.
    /// @throws std::invalid_argument if `solution` belongs to another part.
    /// @throws SolverFailure if the pressure solve fails (solution unchanged).
    ProjectionResult Initialize(IncompressibleSolution& solution) const;

    /// @brief Largest stable step: the cell with the largest
    ///        `(Σ_f A_f max(q_f^out, 0) + ν Σ_f A_f/d_f) / V_i` limits
    ///        `dt = cfl / rate` (explicit upwind convection and two-point
    ///        diffusion stay a convex combination for cfl ≤ 1).
    /// @param solution Current solution.
    /// @param cfl Safety factor in (0, 1].
    /// @param limiting_cell If not null, receives the limiting cell.
    /// @return The step, or +infinity if nothing limits it (rest, ν = 0).
    /// @throws std::invalid_argument for a cfl outside (0, 1] or a foreign solution.
    double EstimateDt(const IncompressibleSolution& solution, double cfl, CellId* limiting_cell = nullptr) const;

    /// @brief Advance `solution` by `dt` (steps A-F above).
    /// @throws std::invalid_argument for a non-positive or non-finite dt or a
    ///         foreign solution.
    /// @throws SolverFailure if the pressure solve fails, a value becomes
    ///         non-finite or the mass check fails; the solution is unchanged.
    IncompressibleStepResult Advance(IncompressibleSolution& solution, double dt) const;

    /// @brief max_i |D_i|/V_i of the face velocities of `solution`.
    double MaxDivergence(const IncompressibleSolution& solution) const;

    /// @brief Checked geometry.
    const ProjectionGeometry& Geometry() const noexcept { return geometry_; }
    /// @brief Pressure operators.
    const PressureProjection& Projection() const noexcept { return projection_; }
    /// @brief Parameters.
    const IncompressibleOptions& Options() const noexcept { return options_; }

private:
    void RequireBound(const IncompressibleSolution& solution) const;

    const ModelPart* fluid_;
    IncompressibleOptions options_;
    ProjectionGeometry geometry_;
    PressureProjection projection_;
    std::vector<Vec2> wall_velocity_;  ///< Per face (FaceIds() order); internal faces unused.
};

}  // namespace cfd::fluid::incompressible
