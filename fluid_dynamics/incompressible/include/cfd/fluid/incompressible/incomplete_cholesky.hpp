#pragma once
/// @file
/// @brief Modified incomplete Cholesky preconditioner without fill-in.

#include <cstdint>
#include <span>
#include <vector>

#include "cfd/fluid/incompressible/preconditioner.hpp"
#include "cfd/fluid/incompressible/sparse_matrix.hpp"

namespace cfd::fluid::incompressible {

/// @brief Preconditioner P = (E + L) E⁻¹ (E + Lᵀ) of a symmetric M-matrix A,
///        with L the strict lower triangle of A and a diagonal E.
///
/// E is chosen so that P nearly keeps the row sums of A (modified incomplete
/// Cholesky, relaxation 0.97): the dropped fill-in is moved to the diagonal,
/// which removes most of the smooth error that makes plain conjugate gradients
/// slow on fine grids. Works for singular (pure Neumann) matrices too.
class IncompleteCholesky : public Preconditioner {
public:
    /// @brief Factorise `A` (symmetric, positive diagonal, non-positive off-diagonal entries).
    /// @throws std::invalid_argument for a non-positive diagonal entry.
    explicit IncompleteCholesky(const SparseMatrix& A);

    /// @brief z = P⁻¹ r. `r` and `z` must have the size of A.
    void Apply(std::span<const double> r, std::span<double> z) const override;

private:
    /// @brief One off-diagonal entry.
    struct Entry {
        std::uint32_t column;  ///< Column index.
        double value;          ///< Matrix value.
    };
    std::vector<std::size_t> lower_start_, upper_start_;  ///< Row offsets into lower_ and upper_.
    std::vector<Entry> lower_, upper_;                    ///< Strict triangles by row.
    std::vector<double> inverse_;                         ///< 1 / E.
};

}  // namespace cfd::fluid::incompressible
