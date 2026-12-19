#pragma once
/// @file
/// @brief Square sparse matrix in compressed-row storage.

#include <cstddef>
#include <span>
#include <vector>

namespace cfd::fluid::incompressible {

/// @brief Entry `(row, column, value)` used to assemble a SparseMatrix.
struct Triplet {
    std::size_t row;     ///< Row index.
    std::size_t column;  ///< Column index.
    double value;        ///< Value (duplicates are summed).
};

/// @brief Square sparse matrix in compressed-row (CSR) storage.
class SparseMatrix {
public:
    /// @brief `n x n` matrix from triplets; duplicate entries are summed.
    /// @throws std::invalid_argument for an index out of range.
    SparseMatrix(std::size_t n, std::vector<Triplet> triplets);

    /// @brief Number of rows (= columns).
    std::size_t Size() const noexcept { return row_start_.size() - 1; }
    /// @brief Number of stored entries.
    std::size_t NonZeros() const noexcept { return values_.size(); }
    /// @brief y = A x. `x` and `y` must have Size() entries and not overlap.
    void Multiply(std::span<const double> x, std::span<double> y) const;
    /// @brief Diagonal entries.
    std::vector<double> Diagonal() const;
    /// @brief Column indices of the stored entries of `row`, increasing.
    std::span<const std::size_t> RowColumns(std::size_t row) const {
        return {columns_.data() + row_start_[row], row_start_[row + 1] - row_start_[row]};
    }
    /// @brief Values of the stored entries of `row`, matching RowColumns().
    std::span<const double> RowValues(std::size_t row) const {
        return {values_.data() + row_start_[row], row_start_[row + 1] - row_start_[row]};
    }
    /// @brief Entry (row, column), 0 if not stored.
    double At(std::size_t row, std::size_t column) const;

private:
    std::vector<std::size_t> row_start_, columns_;
    std::vector<double> values_;
};

}  // namespace cfd::fluid::incompressible
