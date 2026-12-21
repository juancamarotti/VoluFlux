#include "cfd/fluid/incompressible/sparse_matrix.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

#include "cfd/core/parallel.hpp"

namespace cfd::fluid::incompressible {

SparseMatrix::SparseMatrix(std::size_t rows, std::size_t columns, std::vector<Triplet> triplets)
    : column_count_(columns) {
    if (columns > std::numeric_limits<std::uint32_t>::max()) throw std::invalid_argument("SparseMatrix: too many columns");
    for (const Triplet& t : triplets)
        if (t.row >= rows || t.column >= columns) throw std::invalid_argument("SparseMatrix: entry index out of range");
    std::sort(triplets.begin(), triplets.end(),
              [](const Triplet& a, const Triplet& b) { return a.row != b.row ? a.row < b.row : a.column < b.column; });
    row_start_.assign(rows + 1, 0);
    std::size_t last_row = rows;  // row of the last stored entry (n: none yet)
    for (const Triplet& t : triplets) {
        if (t.row == last_row && columns_.back() == t.column) {
            values_.back() += t.value;  // duplicate: sum
            continue;
        }
        columns_.push_back(static_cast<std::uint32_t>(t.column));
        values_.push_back(t.value);
        ++row_start_[t.row + 1];
        last_row = t.row;
    }
    for (std::size_t r = 0; r < rows; ++r) row_start_[r + 1] += row_start_[r];  // counts -> offsets
}

void SparseMatrix::Multiply(std::span<const double> x, std::span<double> y) const {
    const std::size_t n = Size();
    if (x.size() != column_count_ || y.size() != n) throw std::invalid_argument("SparseMatrix::Multiply: size mismatch");
    parallel_for(n, [&](std::size_t r) {
        double sum = 0.0;
        for (std::size_t k = row_start_[r]; k < row_start_[r + 1]; ++k) sum += values_[k] * x[columns_[k]];
        y[r] = sum;
    });
}

SparseMatrix SparseMatrix::Transposed() const {
    SparseMatrix T(column_count_, Size(), {});
    for (std::uint32_t c : columns_) ++T.row_start_[c + 1];
    for (std::size_t r = 0; r < column_count_; ++r) T.row_start_[r + 1] += T.row_start_[r];
    T.columns_.resize(NonZeros());
    T.values_.resize(NonZeros());
    std::vector<std::size_t> next(T.row_start_.begin(), T.row_start_.end() - 1);
    for (std::size_t r = 0; r < Size(); ++r)
        for (std::size_t k = row_start_[r]; k < row_start_[r + 1]; ++k) {
            const std::size_t at = next[columns_[k]]++;
            T.columns_[at] = static_cast<std::uint32_t>(r);  // rows are visited in order, so the columns are increasing
            T.values_[at] = values_[k];
        }
    return T;
}

SparseMatrix SparseMatrix::Times(const SparseMatrix& B) const {
    if (column_count_ != B.Size()) throw std::invalid_argument("SparseMatrix::Times: size mismatch");
    SparseMatrix C(Size(), B.column_count_, {});
    std::vector<double> sum(B.column_count_, 0.0);
    std::vector<std::size_t> last_row(B.column_count_, Size());  // row in which a column was last used
    std::vector<std::uint32_t> used;
    for (std::size_t r = 0; r < Size(); ++r) {
        used.clear();
        for (std::size_t k = row_start_[r]; k < row_start_[r + 1]; ++k)
            for (std::size_t m = B.row_start_[columns_[k]]; m < B.row_start_[columns_[k] + 1]; ++m) {
                const std::uint32_t c = B.columns_[m];
                if (last_row[c] != r) {
                    last_row[c] = r;
                    sum[c] = 0.0;
                    used.push_back(c);
                }
                sum[c] += values_[k] * B.values_[m];
            }
        std::sort(used.begin(), used.end());
        for (std::uint32_t c : used) {
            C.columns_.push_back(c);
            C.values_.push_back(sum[c]);
        }
        C.row_start_[r + 1] = C.columns_.size();
    }
    return C;
}

std::vector<double> SparseMatrix::Diagonal() const {
    std::vector<double> d(Size(), 0.0);
    for (std::size_t r = 0; r < Size(); ++r) d[r] = At(r, r);
    return d;
}

double SparseMatrix::At(std::size_t row, std::size_t column) const {
    if (row >= Size() || column >= column_count_) throw std::out_of_range("SparseMatrix::At: index out of range");
    for (std::size_t k = row_start_[row]; k < row_start_[row + 1]; ++k)
        if (columns_[k] == column) return values_[k];
    return 0.0;
}

}  // namespace cfd::fluid::incompressible
