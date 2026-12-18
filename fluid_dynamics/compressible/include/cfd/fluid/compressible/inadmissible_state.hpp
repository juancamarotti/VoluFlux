#pragma once
/// @file
/// @brief Exception for physically inadmissible flow states.

#include <stdexcept>
#include <string>

namespace cfd::fluid::compressible {

/// @brief Thrown when a state is non-finite or has non-positive density or
///        pressure, or when a boundary flux becomes nonphysical.
///
/// A distinct type lets the time integrator tell an inadmissible trial state
/// (retry with a smaller step) apart from programming or input errors.
class InadmissibleState : public std::domain_error {
public:
    /// @brief Create the exception with a diagnostic message.
    explicit InadmissibleState(const std::string& what) : std::domain_error(what) {}
};

}  // namespace cfd::fluid::compressible
