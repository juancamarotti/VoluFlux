#pragma once
/// @file
/// @brief Interface of the conjugate-gradient preconditioners.

#include <span>

namespace cfd::fluid::incompressible {

/// @brief Approximate inverse P⁻¹ of a matrix, used by conjugate_gradient().
///
/// Implementations must be linear, symmetric and positive definite on the
/// range of the matrix.
class Preconditioner {
public:
    virtual ~Preconditioner() = default;
    /// @brief z = P⁻¹ r. `r` and `z` must have the size of the matrix and not overlap.
    virtual void Apply(std::span<const double> r, std::span<double> z) const = 0;

protected:
    Preconditioner() = default;
    /// @brief Copyable by derived classes only (no slicing).
    Preconditioner(const Preconditioner&) = default;
    /// @brief Assignable by derived classes only.
    Preconditioner& operator=(const Preconditioner&) = default;
};

}  // namespace cfd::fluid::incompressible
