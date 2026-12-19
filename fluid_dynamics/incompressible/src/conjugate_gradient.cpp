#include "cfd/fluid/incompressible/conjugate_gradient.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd::fluid::incompressible {
namespace {

double dot(std::span<const double> a, std::span<const double> b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

}  // namespace

CgResult conjugate_gradient(const SparseMatrix& A, std::span<const double> b, std::span<double> x, double tolerance,
                            std::size_t max_iterations, double reference_norm,
                            const IncompleteCholesky* preconditioner) {
    const std::size_t n = A.Size();
    if (b.size() != n || x.size() != n) throw std::invalid_argument("conjugate_gradient: size mismatch");
    if (!(tolerance > 0.0)) throw std::invalid_argument("conjugate_gradient: tolerance must be positive");
    const std::vector<double> diag = A.Diagonal();
    for (double d : diag)
        if (!(d > 0.0)) throw std::invalid_argument("conjugate_gradient: non-positive diagonal entry");

    const auto precondition = [&](std::span<const double> residual_vector, std::span<double> out) {
        if (preconditioner) return preconditioner->Apply(residual_vector, out);
        for (std::size_t i = 0; i < n; ++i) out[i] = residual_vector[i] / diag[i];
    };

    const double b_norm = std::max(std::sqrt(dot(b, b)), reference_norm);
    if (b_norm == 0.0) {
        std::fill(x.begin(), x.end(), 0.0);
        return {0, 0.0, true};
    }
    std::vector<double> r(n), z(n), p(n), Ap(n);
    A.Multiply(x, r);
    for (std::size_t i = 0; i < n; ++i) r[i] = b[i] - r[i];
    double residual = std::sqrt(dot(r, r)) / b_norm;
    if (residual <= tolerance) return {0, residual, true};
    precondition(r, z);
    p = z;
    double rz = dot(r, z);
    for (std::size_t it = 1; it <= max_iterations; ++it) {
        A.Multiply(p, Ap);
        const double pAp = dot(p, Ap);
        if (!(pAp > 0.0)) return {it, residual, false};  // breakdown (rhs not in the range)
        const double alpha = rz / pAp;
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }
        residual = std::sqrt(dot(r, r)) / b_norm;
        if (!std::isfinite(residual)) return {it, residual, false};
        if (residual <= tolerance) return {it, residual, true};
        precondition(r, z);
        const double rz_new = dot(r, z);
        const double beta = rz_new / rz;
        rz = rz_new;
        for (std::size_t i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
    }
    return {max_iterations, residual, false};
}

}  // namespace cfd::fluid::incompressible
