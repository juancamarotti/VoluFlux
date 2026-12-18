#pragma once
/// @file
/// @brief Exception for a failed incompressible step or pressure solve.

#include <stdexcept>
#include <string>

namespace cfd::fluid::incompressible {

/// @brief Thrown when the pressure solver does not converge, or a step leaves
///        a non-finite or non-solenoidal field. The solution is left unchanged.
class SolverFailure : public std::runtime_error {
public:
    /// @brief Failure with a message naming the cause.
    explicit SolverFailure(const std::string& what) : std::runtime_error(what) {}
};

}  // namespace cfd::fluid::incompressible
