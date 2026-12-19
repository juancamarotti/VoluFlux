#include "cfd/fluid/incompressible/incomplete_cholesky.hpp"

#include <limits>
#include <stdexcept>

namespace cfd::fluid::incompressible {

IncompleteCholesky::IncompleteCholesky(const SparseMatrix& A) {
    constexpr double kRelaxation = 0.97;  // 0: plain incomplete Cholesky, 1: exact row sums
    constexpr double kSafety = 0.25;      // smallest accepted pivot relative to the diagonal
    const std::size_t n = A.Size();
    if (n > std::numeric_limits<std::uint32_t>::max()) throw std::invalid_argument("IncompleteCholesky: matrix too large");
    lower_start_.assign(n + 1, 0);
    upper_start_.assign(n + 1, 0);
    inverse_.assign(n, 0.0);
    std::vector<double> upper_sum(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double diagonal = 0.0;
        const auto columns = A.RowColumns(i);
        const auto values = A.RowValues(i);
        for (std::size_t k = 0; k < columns.size(); ++k) {
            const Entry e{static_cast<std::uint32_t>(columns[k]), values[k]};
            if (columns[k] == i) {
                diagonal = values[k];
            } else if (columns[k] < i) {
                lower_.push_back(e);
            } else {
                upper_.push_back(e);
                upper_sum[i] += values[k];
            }
        }
        if (!(diagonal > 0.0)) throw std::invalid_argument("IncompleteCholesky: non-positive diagonal entry");
        lower_start_[i + 1] = lower_.size();
        upper_start_[i + 1] = upper_.size();
        double pivot = diagonal;
        for (std::size_t k = lower_start_[i]; k < lower_start_[i + 1]; ++k) {
            const Entry& e = lower_[k];
            pivot -= e.value * inverse_[e.column] *
                     (kRelaxation * upper_sum[e.column] + (1.0 - kRelaxation) * e.value);
        }
        inverse_[i] = 1.0 / (pivot < kSafety * diagonal ? diagonal : pivot);
    }
}

void IncompleteCholesky::Apply(std::span<const double> r, std::span<double> z) const {
    const std::size_t n = inverse_.size();
    if (r.size() != n || z.size() != n) throw std::invalid_argument("IncompleteCholesky::Apply: size mismatch");
    for (std::size_t i = 0; i < n; ++i) {
        double s = r[i];
        for (std::size_t k = lower_start_[i]; k < lower_start_[i + 1]; ++k) s -= lower_[k].value * z[lower_[k].column];
        z[i] = s * inverse_[i];
    }
    for (std::size_t i = n; i-- > 0;) {
        double s = 0.0;
        for (std::size_t k = upper_start_[i]; k < upper_start_[i + 1]; ++k) s += upper_[k].value * z[upper_[k].column];
        z[i] -= s * inverse_[i];
    }
}

}  // namespace cfd::fluid::incompressible
