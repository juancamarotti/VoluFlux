#pragma once
/// @file
/// @brief First-order finite-volume solver for the 2D compressible Euler equations.

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "cfd/core/cell_faces.hpp"
#include "cfd/core/cell_field.hpp"
#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/boundary_settings.hpp"
#include "cfd/fluid/compressible/conserved.hpp"
#include "cfd/fluid/compressible/fluid_solution.hpp"
#include "cfd/fluid/compressible/solver_options.hpp"
#include "cfd/fluid/compressible/step_result.hpp"

namespace cfd::fluid::compressible {

/// @brief Cell-centred finite-volume solver for the Euler equations with the
///        numerical choices of SolverOptions: Rusanov or HLLC flux, constant or
///        limited linear reconstruction, reflected or exact slip-wall pressure,
///        forward Euler or SSP-RK2; slip-wall, transmissive and far-field
///        boundaries.
///
/// Linear reconstruction: the gradient of the primitive variables (ρ, u, v, p)
/// of each cell is the weighted least-squares fit (weights 1/|d|²) to the
/// cells sharing an internal face with it; a cell whose neighbours do not
/// span two directions keeps a zero gradient. The Barth-Jespersen limiter
/// keeps every face value within the range of the cell and its neighbours,
/// and a face value with ρ ≤ 0 or p ≤ 0 falls back to the cell average.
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
    /// @param options Numerical choices (defaults: the first-order scheme).
    /// @throws std::invalid_argument for an invalid part or gamma.
    /// @throws std::out_of_range if a condition tag has no boundary type.
    /// @throws std::invalid_argument if a face is Farfield but no far-field
    ///         state is set.
    /// @throws InadmissibleState if the far-field state is inadmissible.
    CompressibleEulerSolver(const ModelPart& fluid, double gamma, const BoundarySettings& boundaries,
                            const SolverOptions& options = {});

    /// @brief Ratio of specific heats.
    double Gamma() const noexcept { return gamma_; }

    /// @brief Numerical choices.
    const SolverOptions& Options() const noexcept { return options_; }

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
        Vec2 from_owner;        ///< Face centroid minus owner centroid.
        Vec2 from_neighbour;    ///< Face centroid minus neighbour centroid (internal faces).
    };
    using Values = std::array<double, 4>;  ///< Primitive variables ρ, u, v, p.
    static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

    /// @brief Throw unless `solution` belongs to this solver's model part.
    void RequireBound(const FluidSolution& solution) const;
    /// @brief Fill `R` (dense) from states `U` (dense).
    void Assemble(const std::vector<Conserved>& U, std::vector<Conserved>& R) const;
    /// @brief Limited gradients of the primitive variables of `U` (Linear only).
    void Reconstruct(const std::vector<Conserved>& U) const;
    /// @brief Conserved state of cell `i` at offset `d` from its centroid.
    Conserved FaceState(const std::vector<Conserved>& U, std::size_t i, const Vec2& d) const;
    /// @brief First admissibility error among `states`, with its cell index.
    bool Admissible(const std::vector<Conserved>& states, std::size_t& bad, std::string& reason) const;

    const ModelPart* fluid_;
    double gamma_;
    SolverOptions options_;  ///< Numerical choices.
    Conserved farfield_{};  ///< Exterior state of Farfield faces (if any).
    std::vector<FaceData> faces_;
    CellFaces cell_faces_;          ///< Faces of every cell.
    mutable std::vector<Conserved> flux_;  ///< Flux times length per face, out of the owner.
    std::vector<double> areas_;     ///< Dense cell areas.
    std::vector<CellId> cell_ids_;  ///< Dense index -> cell ID.
    std::vector<std::array<double, 3>> lsq_;  ///< Inverse least-squares matrix (xx, xy, yy) per cell; 0: none.
    std::vector<Conserved> residual_, stage_residual_, stage_, trial_;  ///< Work buffers.
    mutable std::vector<Values> prim_;                 ///< Primitive variables per cell.
    mutable std::vector<std::array<Vec2, 4>> grad_;    ///< Limited gradients per cell.
};

}  // namespace cfd::fluid::compressible
