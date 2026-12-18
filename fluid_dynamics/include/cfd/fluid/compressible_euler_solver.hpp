#pragma once
/// @file
/// @brief First-order finite-volume solver for the 2D compressible Euler equations.

#include <cstddef>
#include <limits>
#include <vector>

#include "cfd/core/cell_field.hpp"
#include "cfd/core/model_part.hpp"
#include "cfd/fluid/boundary_settings.hpp"
#include "cfd/fluid/conserved.hpp"
#include "cfd/fluid/flux_scheme.hpp"
#include "cfd/fluid/fluid_solution.hpp"
#include "cfd/fluid/step_result.hpp"

namespace cfd::fluid {

/// @brief Cell-centred finite-volume solver: constant reconstruction, Rusanov
///        or HLLC flux (FluxScheme), slip-wall, transmissive and far-field
///        boundaries, forward Euler.
///
/// The semi-discrete balance of cell `i` is `V_i dU_i/dt = -R_i` with the
/// outward integrated flux `R_i = Σ_f A_f F_f`. Each internal face is evaluated
/// once and added to its owner and subtracted from its neighbour. Geometry and
/// boundary types are cached at construction; the model part must outlive the
/// solver.
class CompressibleEulerSolver {
public:
    /// @brief Maximum number of step halvings in Advance().
    static constexpr std::size_t kMaxRetries = 12;

    /// @brief Prepare a solver for `fluid`.
    /// @param fluid Root model part with frozen topology.
    /// @param gamma Ratio of specific heats (> 1).
    /// @param boundaries Type for every condition tag used in `fluid`.
    /// @param flux Numerical flux on internal and far-field faces.
    /// @throws std::invalid_argument for an invalid part or gamma.
    /// @throws std::out_of_range if a condition tag has no boundary type.
    /// @throws std::invalid_argument if a face is Farfield but no far-field
    ///         state is set.
    /// @throws InadmissibleState if the far-field state is inadmissible.
    CompressibleEulerSolver(const ModelPart& fluid, double gamma, const BoundarySettings& boundaries,
                            FluxScheme flux = FluxScheme::Rusanov);

    /// @brief Ratio of specific heats.
    double Gamma() const noexcept { return gamma_; }

    /// @brief Numerical flux on internal and far-field faces.
    FluxScheme Flux() const noexcept { return flux_; }

    /// @brief Stable step estimate `CFL · min_i V_i / Σ_e A_e λ_e` over all faces
    ///        of each cell, with the Rusanov wave speed λ_e of each face.
    ///
    /// Does not clip to an end time; the caller takes `min(t_end - t, dt)`.
    /// @param solution Current admissible solution.
    /// @param cfl Courant number (finite, > 0; 0.4 is a safe start).
    /// @param limiting_cell If not null, receives the cell that limits the step.
    /// @throws std::invalid_argument for a bad CFL or a solution of another part.
    /// @throws InadmissibleState if a state is inadmissible.
    double EstimateDt(const FluidSolution& solution, double cfl, CellId* limiting_cell = nullptr) const;

    /// @brief Outward integrated flux `R_i` of every cell for the current state.
    /// @throws std::invalid_argument for a solution of another part.
    /// @throws InadmissibleState if a state is inadmissible or a slip-wall
    ///         pressure becomes nonphysical.
    CellField<Conserved> ComputeResidual(const FluidSolution& solution) const;

    /// @brief One forward-Euler step `U_i ← U_i - dt R_i / V_i`.
    ///
    /// All fluxes use the old state. If any trial state is inadmissible the step
    /// is halved and retried from the unchanged old state, at most kMaxRetries
    /// times. Only an accepted update is committed; then time and step advance
    /// once.
    /// @param solution Solution to advance; unchanged if an exception is thrown.
    /// @param requested_dt Step to try first (finite, > 0).
    /// @return Accepted step and retry count.
    /// @throws std::invalid_argument for a bad step or a solution of another part.
    /// @throws InadmissibleState if no admissible step was found (names the
    ///         failing cell) or the residual cannot be evaluated.
    StepResult Advance(FluidSolution& solution, double requested_dt);

private:
    /// @brief Cached face data with dense cell indices.
    struct FaceData {
        std::size_t owner;      ///< Dense index of the owner.
        std::size_t neighbour;  ///< Dense index of the neighbour, or kNone.
        double length;          ///< Face length.
        Vec2 normal;            ///< Unit normal out of the owner.
        BoundaryType boundary;  ///< Treatment of a boundary face.
    };
    static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

    /// @brief Throw unless `solution` belongs to this solver's model part.
    void RequireBound(const FluidSolution& solution) const;
    /// @brief Fill `R` (dense) from states `U` (dense).
    void Assemble(const std::vector<Conserved>& U, std::vector<Conserved>& R) const;

    const ModelPart* fluid_;
    double gamma_;
    FluxScheme flux_;  ///< Flux on internal and far-field faces.
    Conserved farfield_{};  ///< Exterior state of Farfield faces (if any).
    std::vector<FaceData> faces_;
    std::vector<double> areas_;     ///< Dense cell areas.
    std::vector<CellId> cell_ids_;  ///< Dense index -> cell ID.
    std::vector<Conserved> residual_, trial_;  ///< Work buffers.
};

}  // namespace cfd::fluid
