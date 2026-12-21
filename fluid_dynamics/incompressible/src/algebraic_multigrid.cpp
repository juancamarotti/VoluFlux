#include "cfd/fluid/incompressible/algebraic_multigrid.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "cfd/core/parallel.hpp"

namespace cfd::fluid::incompressible {
namespace {

constexpr std::size_t kNone = static_cast<std::size_t>(-1);
constexpr std::size_t kCoarsestSize = 100;  // stop coarsening at this size
constexpr std::size_t kLargestDirect = 1000;  // largest dense factorisation if coarsening stalls
constexpr double kStrength = 0.08;          // θ on the finest level, halved on each coarser one
constexpr int kSmootherDegree = 2;          // products with D⁻¹A per smoothing, plus one residual
constexpr double kSmootherRange = 6.0;      // the smoother damps eigenvalues in [λ_max / range, λ_max]

/// Upper bound of the eigenvalues of D⁻¹A (Gershgorin).
double eigenvalue_bound(const SparseMatrix& A, const std::vector<double>& inverse_diagonal) {
    double bound = 0.0;
    for (std::size_t i = 0; i < A.Size(); ++i) {
        double sum = 0.0;
        for (double v : A.RowValues(i)) sum += std::fabs(v);
        bound = std::max(bound, sum * inverse_diagonal[i]);
    }
    return bound;
}

/// A without its weak connections, which are added to the diagonal (row sums are kept).
SparseMatrix strong_part(const SparseMatrix& A, const std::vector<double>& inverse_diagonal, double strength) {
    std::vector<Triplet> t;
    t.reserve(A.NonZeros());
    for (std::size_t i = 0; i < A.Size(); ++i) {
        const auto columns = A.RowColumns(i);
        const auto values = A.RowValues(i);
        for (std::size_t k = 0; k < columns.size(); ++k) {
            const std::size_t j = columns[k];
            const bool strong =
                j == i || values[k] * values[k] * inverse_diagonal[i] * inverse_diagonal[j] > strength * strength;
            t.push_back({i, strong ? j : i, values[k]});
        }
    }
    return SparseMatrix(A.Size(), std::move(t));
}

/// Group the unknowns connected in `S`. Returns the aggregate of every unknown
/// (kNone for an unknown without connections, which the smoother handles
/// alone) and the number of aggregates.
std::pair<std::vector<std::size_t>, std::size_t> aggregate(const SparseMatrix& S) {
    const std::size_t n = S.Size();
    std::vector<std::size_t> group(n, kNone);
    std::size_t count = 0;
    // 1. An unknown whose neighbours are all free forms an aggregate with them.
    for (std::size_t i = 0; i < n; ++i) {
        const auto columns = S.RowColumns(i);
        if (columns.size() < 2 ||
            std::any_of(columns.begin(), columns.end(), [&](std::size_t j) { return group[j] != kNone; }))
            continue;
        for (std::size_t j : columns) group[j] = count;
        ++count;
    }
    // 2. The others join the neighbouring aggregate with the strongest connection.
    const std::vector<std::size_t> first = group;
    for (std::size_t i = 0; i < n; ++i) {
        if (group[i] != kNone) continue;
        double strongest = 0.0;
        for (std::size_t k = 0; k < S.RowColumns(i).size(); ++k) {
            const std::size_t j = S.RowColumns(i)[k];
            const double v = std::fabs(S.RowValues(i)[k]);
            if (j != i && first[j] != kNone && v > strongest) {
                strongest = v;
                group[i] = first[j];
            }
        }
    }
    // 3. What is left (no aggregate next to it) groups with its free neighbours.
    for (std::size_t i = 0; i < n; ++i) {
        if (group[i] != kNone || S.RowColumns(i).size() < 2) continue;
        for (std::size_t j : S.RowColumns(i))
            if (group[j] == kNone) group[j] = count;
        ++count;
    }
    return {std::move(group), count};
}

}  // namespace

AlgebraicMultigrid::AlgebraicMultigrid(SparseMatrix A) {
    double strength = kStrength;
    for (;; strength *= 0.5) {
        const std::size_t n = A.Size();
        std::vector<double> inverse = A.Diagonal();
        for (double& d : inverse) {
            if (!(d > 0.0)) throw std::invalid_argument("AlgebraicMultigrid: non-positive diagonal entry");
            d = 1.0 / d;
        }
        const double bound = eigenvalue_bound(A, inverse);
        const std::vector<double> zero(n, 0.0);
        levels_.push_back({std::move(A), SparseMatrix(0, {}), SparseMatrix(0, {}), std::move(inverse), bound, zero, zero,
                           zero, zero, zero, zero});
        Level& level = levels_.back();
        if (n <= kCoarsestSize) break;
        const SparseMatrix strong = strong_part(level.A, level.inverse_diagonal, strength);
        const auto [group, count] = aggregate(strong);
        if (count == 0 || 10 * count > 9 * n) break;  // no useful coarser level
        // P = (I − ω D⁻¹ S) T with T the piecewise constant interpolation.
        std::vector<double> strong_inverse = strong.Diagonal();
        for (double& d : strong_inverse) d = 1.0 / d;
        const double omega = 4.0 / (3.0 * eigenvalue_bound(strong, strong_inverse));
        std::vector<Triplet> t;
        t.reserve(strong.NonZeros() + n);
        for (std::size_t i = 0; i < n; ++i) {
            if (group[i] == kNone) continue;
            t.push_back({i, group[i], 1.0});
            for (std::size_t k = 0; k < strong.RowColumns(i).size(); ++k)
                t.push_back({i, group[strong.RowColumns(i)[k]], -omega * strong_inverse[i] * strong.RowValues(i)[k]});
        }
        level.P = SparseMatrix(n, count, std::move(t));
        level.R = level.P.Transposed();
        A = level.R.Times(level.A.Times(level.P));
    }
    if (levels_.back().A.Size() <= kLargestDirect) FactoriseCoarsest();
}

double AlgebraicMultigrid::OperatorComplexity() const {
    if (levels_.front().A.NonZeros() == 0) return 1.0;
    double sum = 0.0;
    for (const Level& level : levels_) sum += static_cast<double>(level.A.NonZeros());
    return sum / static_cast<double>(levels_.front().A.NonZeros());
}

void AlgebraicMultigrid::FactoriseCoarsest() {
    const SparseMatrix& A = levels_.back().A;
    const std::size_t n = A.Size();
    factor_.assign(n * n, 0.0);
    inverse_pivot_.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < A.RowColumns(i).size(); ++k) factor_[i * n + A.RowColumns(i)[k]] = A.RowValues(i)[k];
    std::vector<double> scaled(n);  // L_ik D_k of the current row
    for (std::size_t i = 0; i < n; ++i) {
        double* row = &factor_[i * n];
        const double diagonal = row[i];
        double pivot = diagonal;
        for (std::size_t j = 0; j < i; ++j) {
            double s = row[j];
            for (std::size_t k = 0; k < j; ++k) s -= scaled[k] * factor_[j * n + k];
            scaled[j] = inverse_pivot_[j] > 0.0 ? s : 0.0;
            row[j] = scaled[j] * inverse_pivot_[j];
            pivot -= scaled[j] * row[j];
        }
        // A vanishing pivot is the free constant of a singular region: its unknown is set to 0.
        inverse_pivot_[i] = pivot > 1e-12 * diagonal ? 1.0 / pivot : 0.0;
    }
}

void AlgebraicMultigrid::SolveCoarsest(std::span<const double> b, std::span<double> x) const {
    const std::size_t n = inverse_pivot_.size();
    for (std::size_t i = 0; i < n; ++i) {
        double s = b[i];
        for (std::size_t k = 0; k < i; ++k) s -= factor_[i * n + k] * x[k];
        x[i] = s;
    }
    for (std::size_t i = 0; i < n; ++i) x[i] *= inverse_pivot_[i];
    for (std::size_t i = n; i-- > 0;)
        for (std::size_t k = 0; k < i; ++k) x[k] -= factor_[i * n + k] * x[i];
}

void AlgebraicMultigrid::Smooth(const Level& level, std::span<const double> r, std::span<double> c) const {
    // Chebyshev iteration for A c = r from c = 0 on [λ_max / range, λ_max].
    const std::size_t n = r.size();
    const std::vector<double>& inverse = level.inverse_diagonal;
    const double upper = level.max_eigenvalue, lower = upper / kSmootherRange;
    const double centre = 0.5 * (upper + lower), half = 0.5 * (upper - lower), sigma = centre / half;
    double rho = 1.0 / sigma;
    parallel_for(n, [&](std::size_t i) { c[i] = level.d[i] = inverse[i] * r[i] / centre; });
    for (int step = 1; step < kSmootherDegree; ++step) {
        level.A.Multiply(c, level.t);
        const double next = 1.0 / (2.0 * sigma - rho);
        parallel_for(n, [&](std::size_t i) {
            level.d[i] = next * rho * level.d[i] + 2.0 * next / half * inverse[i] * (r[i] - level.t[i]);
            c[i] += level.d[i];
        });
        rho = next;
    }
}

void AlgebraicMultigrid::Cycle(std::size_t index, std::span<const double> b, std::span<double> x) const {
    const Level& level = levels_[index];
    if (index + 1 == levels_.size()) {
        if (inverse_pivot_.empty()) return Smooth(level, b, x);
        return SolveCoarsest(b, x);
    }
    const Level& coarse = levels_[index + 1];
    const std::size_t n = b.size();
    Smooth(level, b, x);
    level.A.Multiply(x, level.t);
    parallel_for(n, [&](std::size_t i) { level.r[i] = b[i] - level.t[i]; });
    level.R.Multiply(level.r, coarse.b);
    Cycle(index + 1, coarse.b, coarse.x);
    level.P.Multiply(coarse.x, level.c);
    parallel_for(n, [&](std::size_t i) { x[i] += level.c[i]; });
    level.A.Multiply(x, level.t);
    parallel_for(n, [&](std::size_t i) { level.r[i] = b[i] - level.t[i]; });
    Smooth(level, level.r, level.c);
    parallel_for(n, [&](std::size_t i) { x[i] += level.c[i]; });
}

void AlgebraicMultigrid::Apply(std::span<const double> r, std::span<double> z) const {
    const std::size_t n = levels_.front().A.Size();
    if (r.size() != n || z.size() != n) throw std::invalid_argument("AlgebraicMultigrid::Apply: size mismatch");
    Cycle(0, r, z);
}

}  // namespace cfd::fluid::incompressible
