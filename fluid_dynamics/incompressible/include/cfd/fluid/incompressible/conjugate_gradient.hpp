#pragma once
/// @file
/// @brief Jacobi-preconditioned conjugate gradients.

#include <cstddef>
#include <span>

#include "cfd/fluid/incompressible/incomplete_cholesky.hpp"
#include "cfd/fluid/incompressible/sparse_matrix.hpp"

namespace cfd::fluid::incompressible {

/// @brief Outcome of conjugate_gradient().
struct CgResult {
    std::size_t iterations;  ///< Iterations performed.
    double residual;         ///< Final ‖b − A x‖₂ / max(‖b‖₂, reference_norm).
    bool converged;          ///< True if residual ≤ tolerance.
};

/// @brief Solve A x = b by preconditioned conjugate gradients, starting from the given `x`.
///
/// `A` must be symmetric positive semidefinite with a positive diagonal; for
/// a singular `A` the right-hand side must lie in its range (the iteration
/// then converges to a solution, defined up to the null space).
/// @param A System matrix.
/// @param b Right-hand side.
/// @param x Initial guess; returns the solution.
/// @param tolerance Relative residual ‖b − A x‖ / max(‖b‖, reference_norm) to reach.
/// @param max_iterations Iteration limit.
/// @param reference_norm Scale of a meaningful right-hand side. When `b` is only
///        round-off (an already solved system), a tolerance relative to ‖b‖
///        cannot be reached; relative to this scale it is met at once.
/// @param preconditioner Preconditioner of `A`; null: Jacobi (diagonal).
/// @throws std::invalid_argument for mismatched sizes, a non-positive
///         diagonal entry or a non-positive tolerance.
CgResult conjugate_gradient(const SparseMatrix& A, std::span<const double> b, std::span<double> x, double tolerance,
                            std::size_t max_iterations, double reference_norm = 0.0,
                            const IncompleteCholesky* preconditioner = nullptr);

}  // namespace cfd::fluid::incompressible
