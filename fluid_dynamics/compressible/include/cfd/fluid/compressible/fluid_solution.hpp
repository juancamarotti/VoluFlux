#pragma once
/// @file
/// @brief Solver-owned flow state of a fluid model part.

#include <cstddef>

#include "cfd/core/cell_field.hpp"
#include "cfd/core/model_part.hpp"
#include "cfd/fluid/compressible/conserved.hpp"

namespace cfd::fluid::compressible {

class CompressibleEulerSolver;

/// @brief Conserved state per cell plus the current time and step count.
///
/// Bound to one root model part with frozen topology; the part must outlive
/// the solution. All states start as zero (inadmissible) and must be
/// initialized through State() before the first step. Time and step advance
/// through CompressibleEulerSolver::Advance, after an accepted update, or
/// through ResumeAt() when a stopped run continues.
class FluidSolution {
public:
    /// @brief Zero-initialized solution over all cells of `fluid`.
    /// @throws std::invalid_argument if `fluid` is not a root part with frozen topology.
    explicit FluidSolution(const ModelPart& fluid);

    /// @brief State of a cell. @throws std::out_of_range for an unknown cell ID.
    const Conserved& State(CellId id) const { return state_.At(id); }
    /// @copydoc State(CellId) const
    Conserved& State(CellId id) { return state_.At(id); }

    /// @brief All states with dense indexing (root.CellIds() order).
    const CellField<Conserved>& Field() const noexcept { return state_; }

    /// @brief The root model part this solution is bound to.
    const ModelPart& Part() const noexcept { return *part_; }

    double Time() const noexcept { return time_; }        ///< Simulated time.
    std::size_t Step() const noexcept { return step_; }   ///< Accepted steps so far.

    /// @brief Set time and step count of a restored state (continuing a stopped run).
    void ResumeAt(double time, std::size_t step) noexcept {
        time_ = time;
        step_ = step;
    }

private:
    friend class CompressibleEulerSolver;

    const ModelPart* part_;
    CellField<Conserved> state_;
    double time_ = 0.0;
    std::size_t step_ = 0;
};

}  // namespace cfd::fluid::compressible
