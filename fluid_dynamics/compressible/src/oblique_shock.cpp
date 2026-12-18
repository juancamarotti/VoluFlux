#include "cfd/fluid/compressible/oblique_shock.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

#include "cfd/fluid/compressible/ideal_gas.hpp"

namespace cfd::fluid::compressible {

namespace {

/// @brief Deflection θ(β) of the θ-β-M relation.
double deflection_of(double beta, double mach, double gamma) {
    const double m2 = mach * mach;
    const double s = std::sin(beta);
    const double num = 2.0 / std::tan(beta) * (m2 * s * s - 1.0);
    const double den = m2 * (gamma + std::cos(2.0 * beta)) + 2.0;
    return std::atan(num / den);
}

/// @brief Throw unless mach > 1 and gamma > 1.
void check_input(double mach, double gamma) {
    validate_gamma(gamma);
    if (!(mach > 1.0) || !std::isfinite(mach))
        throw std::invalid_argument("ObliqueShock: upstream Mach number " + std::to_string(mach) +
                                    " must be greater than 1");
}

/// @brief Shock angle of maximum deflection (θ(β) is unimodal on (μ, π/2)).
double beta_of_max_deflection(double mach, double gamma) {
    double lo = std::asin(1.0 / mach), hi = 0.5 * std::numbers::pi;
    for (int k = 0; k < 200; ++k) {
        const double a = lo + (hi - lo) / 3.0, b = hi - (hi - lo) / 3.0;
        (deflection_of(a, mach, gamma) < deflection_of(b, mach, gamma) ? lo : hi) = (a + b) * 0.5;
    }
    return 0.5 * (lo + hi);
}

}  // namespace

double ObliqueShock::MaxDeflection(double mach, double gamma) {
    check_input(mach, gamma);
    return deflection_of(beta_of_max_deflection(mach, gamma), mach, gamma);
}

ObliqueShock::ObliqueShock(double mach, double deflection, double gamma) {
    check_input(mach, gamma);
    const double beta_max = beta_of_max_deflection(mach, gamma);
    const double theta_max = deflection_of(beta_max, mach, gamma);
    if (!(deflection >= 0.0) || !(deflection < theta_max))
        throw std::invalid_argument("ObliqueShock: deflection " + std::to_string(deflection) +
                                    " rad is outside [0, " + std::to_string(theta_max) +
                                    ") (the shock detaches at the maximum)");
    // θ(β) rises monotonically from 0 at the Mach angle to θ_max: bisect.
    double lo = std::asin(1.0 / mach), hi = beta_max;
    for (int k = 0; k < 200; ++k) {
        const double mid = 0.5 * (lo + hi);
        (deflection_of(mid, mach, gamma) < deflection ? lo : hi) = mid;
    }
    beta_ = 0.5 * (lo + hi);

    const double mn1 = mach * std::sin(beta_);
    const double mn1_2 = mn1 * mn1;
    pressure_ratio_ = 1.0 + 2.0 * gamma / (gamma + 1.0) * (mn1_2 - 1.0);
    density_ratio_ = (gamma + 1.0) * mn1_2 / ((gamma - 1.0) * mn1_2 + 2.0);
    const double mn2 = std::sqrt((1.0 + 0.5 * (gamma - 1.0) * mn1_2) / (gamma * mn1_2 - 0.5 * (gamma - 1.0)));
    downstream_mach_ = mn2 / std::sin(beta_ - deflection);
}

}  // namespace cfd::fluid::compressible
