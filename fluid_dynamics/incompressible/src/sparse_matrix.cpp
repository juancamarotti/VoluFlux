#include "cfd/fluid/incompressible/sparse_matrix.hpp"

#include <algorithm>
#include <stdexcept>

namespace cfd::fluid::incompressible {

SparseMatrix::SparseMatrix(std::size_t n, std::vector<Triplet> triplets) {
    for (const Triplet& t : triplets)
        if (t.row >= n || t.column >= n) throw std::invalid_argument("SparseMatrix: entry index out of range");
    std::sort(triplets.begin(), triplets.end(),
              [](const Triplet& a, const Triplet& b) { return a.row != b.row ? a.row < b.row : a.column < b.column; });
    row_start_.assign(n + 1, 0);
    std::size_t last_row = n;  // row of the last stored entry (n: none yet)
    for (const Triplet& t : triplets) {
        if (t.row == last_row && columns_.back() == t.column) {
            values_.back() += t.value;  // duplicate: sum
            continue;
        }
        columns_.push_back(t.column);
        values_.push_back(t.value);
        ++row_start_[t.row + 1];
        last_row = t.row;
    }
    for (std::size_t r = 0; r < n; ++r) row_start_[r + 1] += row_start_[r];  // counts -> offsets
}

void SparseMatrix::Multiply(std::span<const double> x, std::span<double> y) const {
    const std::size_t n = Size();
    if (x.size() != n || y.size() != n) throw std::invalid_argument("SparseMatrix::Multiply: size mismatch");
    for (std::size_t r = 0; r < n; ++r) {
        double sum = 0.0;
        for (std::size_t k = row_start_[r]; k < row_start_[r + 1]; ++k) sum += values_[k] * x[columns_[k]];
        y[r] = sum;
    }
}

std::vector<double> SparseMatrix::Diagonal() const {
    std::vector<double> d(Size(), 0.0);
    for (std::size_t r = 0; r < Size(); ++r) d[r] = At(r, r);
    return d;
}

double SparseMatrix::At(std::size_t row, std::size_t column) const {
    if (row >= Size() || column >= Size()) throw std::out_of_range("SparseMatrix::At: index out of range");
    for (std::size_t k = row_start_[row]; k < row_start_[row + 1]; ++k)
        if (columns_[k] == column) return values_[k];
    return 0.0;
}

}  // namespace cfd::fluid::incompressible
