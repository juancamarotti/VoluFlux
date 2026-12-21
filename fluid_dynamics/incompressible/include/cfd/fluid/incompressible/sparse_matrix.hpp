#pragma once
/// @file
/// @brief Sparse matrix in compressed-row storage.

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace cfd::fluid::incompressible {

/// @brief Entry `(row, column, value)` used to assemble a SparseMatrix.
struct Triplet {
    std::size_t row;     ///< Row index.
    std::size_t column;  ///< Column index.
    double value;        ///< Value (duplicates are summed).
};

/// @brief Sparse matrix in compressed-row (CSR) storage.
class SparseMatrix {
public:
    /// @brief `n x n` matrix from triplets; duplicate entries are summed.
    /// @throws std::invalid_argument for an index out of range or 2³² or more columns.
    SparseMatrix(std::size_t n, std::vector<Triplet> triplets) : SparseMatrix(n, n, std::move(triplets)) {}
    /// @brief `rows x columns` matrix from triplets; duplicate entries are summed.
    /// @throws std::invalid_argument for an index out of range or 2³² or more columns.
    SparseMatrix(std::size_t rows, std::size_t columns, std::vector<Triplet> triplets);

    /// @brief Number of rows (= columns of a square matrix).
    std::size_t Size() const noexcept { return row_start_.size() - 1; }
    /// @brief Number of columns.
    std::size_t ColumnCount() const noexcept { return column_count_; }
    /// @brief Number of stored entries.
    std::size_t NonZeros() const noexcept { return values_.size(); }
    /// @brief y = A x. `x` has ColumnCount() and `y` Size() entries; they must not overlap.
    void Multiply(std::span<const double> x, std::span<double> y) const;
    /// @brief Aᵀ.
    SparseMatrix Transposed() const;
    /// @brief The product A B.
    /// @throws std::invalid_argument if the sizes do not match.
    SparseMatrix Times(const SparseMatrix& B) const;
    /// @brief Diagonal entries of a square matrix.
    std::vector<double> Diagonal() const;
    /// @brief Column indices of the stored entries of `row`, increasing.
    std::span<const std::uint32_t> RowColumns(std::size_t row) const {
        return {columns_.data() + row_start_[row], row_start_[row + 1] - row_start_[row]};
    }
    /// @brief Values of the stored entries of `row`, matching RowColumns().
    std::span<const double> RowValues(std::size_t row) const {
        return {values_.data() + row_start_[row], row_start_[row + 1] - row_start_[row]};
    }
    /// @brief Entry (row, column), 0 if not stored.
    double At(std::size_t row, std::size_t column) const;

private:
    std::size_t column_count_;
    std::vector<std::size_t> row_start_;
    std::vector<std::uint32_t> columns_;  ///< 32 bits: less memory to read in Multiply().
    std::vector<double> values_;
};

}  // namespace cfd::fluid::incompressible
