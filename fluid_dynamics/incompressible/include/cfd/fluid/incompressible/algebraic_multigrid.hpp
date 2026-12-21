#pragma once
/// @file
/// @brief Algebraic multigrid preconditioner (smoothed aggregation).

#include <cstddef>
#include <span>
#include <vector>

#include "cfd/fluid/incompressible/preconditioner.hpp"
#include "cfd/fluid/incompressible/sparse_matrix.hpp"

namespace cfd::fluid::incompressible {

/// @brief One V-cycle of smoothed-aggregation multigrid as preconditioner of a
///        symmetric M-matrix (the pressure matrix).
///
/// The coarser levels are built from the matrix alone, so cut and merged cells
/// need no coarse mesh:
/// - strongly connected unknowns, |a_ij| > θ √(a_ii a_jj), are grouped into
///   aggregates, which become the unknowns of the next level;
/// - the interpolation P is piecewise constant over the aggregates, smoothed
///   by one damped Jacobi step; the coarse matrix is Pᵀ A P;
/// - the coarsest level is solved directly. In a singular (pure Neumann)
///   region the undetermined constant is fixed by setting one unknown to 0.
///
/// The smoother is a Chebyshev polynomial in D⁻¹A. It needs only matrix-vector
/// products and is the same before and after the coarse correction, which
/// keeps the cycle symmetric. The number of conjugate-gradient iterations is
/// nearly independent of the grid size.
///
/// Apply() uses work arrays of the object: do not call it from two threads at once.
class AlgebraicMultigrid : public Preconditioner {
public:
    /// @brief Build the levels for `A` (symmetric, positive diagonal, non-positive off-diagonal entries).
    /// @throws std::invalid_argument for a non-positive diagonal entry.
    explicit AlgebraicMultigrid(SparseMatrix A);

    /// @brief z = one V-cycle for A z = r, starting from 0.
    void Apply(std::span<const double> r, std::span<double> z) const override;

    /// @brief Number of levels, the finest included.
    std::size_t Levels() const noexcept { return levels_.size(); }
    /// @brief Stored entries of all level matrices divided by those of the finest.
    double OperatorComplexity() const;

private:
    /// @brief Matrix, transfer operators and work arrays of one level.
    struct Level {
        SparseMatrix A;                        ///< Level matrix.
        SparseMatrix P;                        ///< Interpolation from the next level (empty on the coarsest).
        SparseMatrix R;                        ///< Pᵀ.
        std::vector<double> inverse_diagonal;  ///< 1 / a_ii.
        double max_eigenvalue;                 ///< Upper bound of the eigenvalues of D⁻¹A.
        /// @brief Work arrays: right-hand side, solution, residual, correction, search direction, product.
        mutable std::vector<double> b, x, r, c, d, t;
    };

    /// @brief c = Chebyshev polynomial in D⁻¹A applied to D⁻¹ r.
    void Smooth(const Level& level, std::span<const double> r, std::span<double> c) const;
    /// @brief x = V-cycle for the level system with right-hand side b.
    void Cycle(std::size_t index, std::span<const double> b, std::span<double> x) const;
    /// @brief Dense L D Lᵀ factorisation of the coarsest matrix.
    void FactoriseCoarsest();
    /// @brief Direct solve on the coarsest level.
    void SolveCoarsest(std::span<const double> b, std::span<double> x) const;

    std::vector<Level> levels_;
    std::vector<double> factor_;         ///< Unit lower triangle L of the coarsest matrix, row by row.
    std::vector<double> inverse_pivot_;  ///< 1 / D of the coarsest matrix, 0 for a singular direction.
};

}  // namespace cfd::fluid::incompressible
