#pragma once
/// @file
/// @brief Outcome of one accepted time step.

#include <cstddef>

namespace cfd::fluid::compressible {

/// @brief Result of CompressibleEulerSolver::Advance.
struct StepResult {
    double accepted_dt;   ///< Step actually taken: `requested_dt / 2^retries`.
    std::size_t retries;  ///< Number of halvings needed for an admissible state.
};

}  // namespace cfd::fluid::compressible
