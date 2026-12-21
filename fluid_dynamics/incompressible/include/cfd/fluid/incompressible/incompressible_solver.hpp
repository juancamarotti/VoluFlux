#pragma once
/// @file
/// @brief Projection solver for the incompressible Navier-Stokes equations.

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "cfd/core/model_part.hpp"
#include "cfd/fluid/incompressible/incompressible_boundaries.hpp"
#include "cfd/fluid/incompressible/incompressible_options.hpp"
#include "cfd/fluid/incompressible/incompressible_solution.hpp"
#include "cfd/fluid/incompressible/pressure_projection.hpp"
#include "cfd/fluid/incompressible/projection_geometry.hpp"
#include "cfd/fluid/incompressible/spalart_allmaras.hpp"
#include "cfd/fluid/incompressible/wall_force.hpp"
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
///        cut-cell mesh with walls, inflows and outflows (IncompressibleBoundaries).
///
/// One step of size dt, with s = dt/ρ:
/// - A. predictor `u*_i = u_i + dt/V_i [−Σ_f A_f q_f u_up + ν Σ_f A_f (u_nb − u_i)/d_f]`:
///   upwind convection by the face velocities q_f and two-point viscous fluxes.
///   On a wall or inflow face u_nb is the boundary velocity and d_f the
///   centroid-to-face distance; an inflow brings in its velocity; an outflow
///   carries out u_O and has no viscous flux (zero normal gradient);
/// - B. predicted face velocities `q*_f = (w_O u*_O + w_N u*_N)·n_f`, weights from
///   the projected distances of the two centroids to the face; walls keep
///   u_w·n = 0, inflows u_in·n, outflows take u*_O·n;
/// - C. pressure `M p = −(ρ/dt) D(q*)` (PressureProjection: outflow pressure
///   fixed, region gauge where no outflow);
/// - D. faces `q_f = q*_f − s (p_N − p_O)/d_f` (p_N = p_out on outflow faces);
/// - E. cells `u_i = u*_i − s G_i(p)` with the least-squares cell gradient;
/// - F. mass check in every cell (IncompressibleOptions::mass_tolerance).
///
/// With a turbulence model (IncompressibleOptions::turbulence) the viscous flux
/// is `(ν + ν_t)(∇u + ∇uᵀ)·n` with the eddy viscosity ν_t interpolated to the
/// face (0 on walls), and every stage also advances ν̃: the same convection
/// scheme, diffusion with (ν + ν̃)/σ, explicit production and point-implicit
/// destruction, which keeps ν̃ ≥ 0. ν̃ is 0 on walls and has zero normal
/// gradient on outflows.
///
/// The pressure is the full pressure of the step; a connected region without an
/// outflow is gauged to zero mean. Every step works on copies: a failure leaves
/// the solution unchanged.
class IncompressibleSolver {
public:
    /// @brief Prepare the solver for `fluid` (which must outlive it).
    /// @param fluid Fluid model part.
    /// @param boundaries Condition of every boundary tag (a WallVelocities
    ///        converts to walls only).
    /// @param options Physical and numerical parameters.
    /// @throws std::invalid_argument for a non-positive density, a negative or
    ///         non-finite viscosity, invalid geometry (ProjectionGeometry), a
    ///         boundary tag without a condition, a wall velocity with a normal
    ///         component on any of its faces, or an embedded wall that is not a
    ///         stationary wall; with a turbulence model also for ν = 0 or a
    ///         non-positive inflow value.
    IncompressibleSolver(const ModelPart& fluid, const IncompressibleBoundaries& boundaries,
                         const IncompressibleOptions& options);

    /// @brief Set the face velocities from the cell velocities (interpolated;
    ///        walls 0, inflows u_in·n, outflows u_O·n) and project them with a
    ///        pseudo-pressure that is zero on outflows, so the run starts from a discretely
    ///        divergence-free field; the cell velocities get the matching
    ///        correction and the pressure is reset to 0.
    /// @throws std::invalid_argument if `solution` belongs to another part.
    /// @throws SolverFailure if the pressure solve fails (solution unchanged).
    ProjectionResult Initialize(IncompressibleSolution& solution) const;

    /// @brief Largest stable step: the cell with the largest
    ///        `(Σ_f A_f max(q_f^out, 0) + ν Σ_f A_f/d_f) / V_i` limits
    ///        `dt = cfl / rate` (explicit upwind convection and two-point
    ///        diffusion stay a convex combination for cfl ≤ 1). With a
    ///        turbulence model ν is replaced by (ν + ν̃)/σ, the largest diffusivity.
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

    /// @brief Force of the fluid on the embedded solid. The wall pressure is
    ///        the cell pressure extrapolated to the face centroid with a
    ///        least-squares gradient over the face neighbours (exact for linear
    ///        pressure); the viscous stress is the two-point wall flux of the scheme.
    /// @throws std::invalid_argument if `solution` belongs to another part.
    WallForce SolidForce(const IncompressibleSolution& solution) const;

    /// @brief Eddy viscosity ν_t per cell in `CellIds()` order (0 without a turbulence model).
    /// @throws std::invalid_argument if `solution` belongs to another part.
    std::vector<double> EddyViscosity(const IncompressibleSolution& solution) const;

    /// @brief Largest wall distance y⁺ = d u_τ/ν of a cell next to a wall, with
    ///        u_τ² = ν |u_tangential − u_wall|/d. About 1 or less resolves the
    ///        layer at the wall, which the turbulence model needs. 0 without walls or for ν = 0.
    /// @throws std::invalid_argument if `solution` belongs to another part.
    double MaxWallYPlus(const IncompressibleSolution& solution) const;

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
    /// @brief Wall and inflow velocities at time `t`, per face (0 elsewhere).
    std::vector<Vec2> BoundaryVelocities(double t) const;
    /// @brief Predicted face velocities of cell velocities `u` (step B), with
    ///        boundary velocities `ub`.
    std::vector<double> FaceVelocities(std::span<const Vec2> u, std::span<const Vec2> ub) const;
    /// @brief Least-squares gradients of both velocity components in cell `i`, optionally limited.
    std::array<Vec2, 2> GradientOf(std::size_t i, std::span<const Vec2> u, std::span<const Vec2> ub, bool limited) const;
    /// @brief Limited gradients of all cells.
    std::vector<std::array<Vec2, 2>> LimitedGradients(std::span<const Vec2> u, std::span<const Vec2> ub) const;
    /// @brief Unlimited gradients of the cells next to a skewed face (0 elsewhere).
    std::vector<std::array<Vec2, 2>> SkewCellGradients(std::span<const Vec2> u, std::span<const Vec2> ub) const;
    /// @brief Convection and viscous rates Σ_f fluxes per cell (step A, not divided by V).
    /// @param u Transported cell values.
    /// @param q Face velocities.
    /// @param ub Wall and inflow values.
    /// @param diffusivity Per face; empty: ν everywhere.
    std::vector<Vec2> Rates(std::span<const Vec2> u, std::span<const double> q, std::span<const Vec2> ub,
                            std::span<const double> diffusivity) const;
    /// @brief Cell values interpolated to the faces. `inflow` is the value of
    ///        entering fluid; walls get 0, outflows the cell value.
    std::vector<double> FaceValues(std::span<const double> cell, double inflow) const;
    /// @brief Diffusivity (ν + ν̃)/σ of the turbulence equation per face.
    std::vector<double> TurbulenceDiffusivity(std::span<const double> nu_tilde) const;
    /// @brief One explicit stage of length `dt`: new cell velocities (before the
    ///        projection) and, with a turbulence model, new ν̃.
    void Stage(std::vector<Vec2>& u, std::vector<double>& nu_tilde, std::span<const double> q, std::span<const Vec2> ub,
               double dt) const;

    std::vector<IncompressibleBoundaries::Kind> kind_;            ///< Per face (FaceIds() order); internal unused.
    std::vector<IncompressibleBoundaries::Boundary> boundary_;    ///< Per face: its boundary condition.
    /// @brief Geometry of the skew correction of one internal face.
    struct SkewFace {
        std::size_t face;   ///< Dense face index.
        double weight;      ///< Interpolation weight of the neighbour.
        Vec2 gradient;      ///< n − (x_N − x_O)/d_f: the part of n the two-point gradient misses.
        Vec2 offset;        ///< x_f minus the interpolation point on the centroid line.
    };
    std::vector<SkewFace> skew_;                                  ///< Internal faces that need a correction.
    std::vector<std::size_t> skew_cells_;                         ///< Cells next to a skewed face, increasing.
    std::vector<std::size_t> solid_faces_;                        ///< Faces on the embedded solid.
    std::vector<Vec2> face_centroid_;                             ///< Per face centroid.
    std::optional<SpalartAllmaras> turbulence_;                   ///< Turbulence model, if any.
    std::vector<double> wall_distance_;                           ///< Per cell, with a turbulence model.
};

}  // namespace cfd::fluid::incompressible
